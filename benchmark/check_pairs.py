"""Apply the rules that need coordinates, and measure the occlusion.

select_pairs.py produces candidates from metadata alone. This downloads
both structures, superposes them, puts the holo ligand where the crystal
says it goes in the apo frame, and asks how much of the apo receptor is
already standing there.

A pair that fails rule 2, 6 or 7 is dropped here, before any docking, and
the reason is recorded. Nothing is dropped later.

  python check_pairs.py --candidates candidates.json --out pairs.json
"""

import argparse
import json
import math
import pathlib
import sys
import urllib.error
import urllib.request

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from dockcheck import receptor as rc

MIN_IDENTITY = 0.95      # rule 2
APO_CLEAR_RADIUS = 5.0   # rule 6
MAX_SUPERPOSE_RMSD = 2.0  # rule 7
MIN_MATCHED_CA = 50

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U", "PYL": "O",
}


def download(pdb_id, cache):
    """Fetch a structure, once, as PDB.

    The PDB stopped generating legacy PDB files for newer depositions,
    so asking only for .pdb quietly skips them. That is not a neutral
    gap: recent entries are where the modern drug-like co-crystals are,
    and leaving them out biases the set towards old structures with
    weak fragment ligands. When .pdb is gone, mmCIF is fetched and
    converted instead.
    """
    cache = pathlib.Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / ("%s.pdb" % pdb_id.upper())
    if path.exists() and path.stat().st_size > 0:
        return str(path)
    url = "https://files.rcsb.org/download/%s.pdb" % pdb_id.upper()
    try:
        with urllib.request.urlopen(url, timeout=120) as r:
            data = r.read()
        path.write_bytes(data)
        return str(path)
    except urllib.error.HTTPError as e:
        if e.code != 404:
            raise
    import gemmi
    cif = cache / ("%s.cif" % pdb_id.upper())
    if cif.exists() == False or cif.stat().st_size == 0:
        url = "https://files.rcsb.org/download/%s.cif" % pdb_id.upper()
        with urllib.request.urlopen(url, timeout=120) as r:
            cif.write_bytes(r.read())
    structure = gemmi.read_structure(str(cif))
    structure.setup_entities()
    structure.write_pdb(str(path))
    return str(path)


def ca_by_residue(path, chain=None):
    """{(chain, resseq): (xyz, one_letter)} for every alpha carbon.

    One chain per structure is a selection rule, so when no chain is
    named the first one seen wins and any other is ignored. A crystal
    with two copies in the asymmetric unit should not contribute both.
    """
    out = {}
    first_chain = chain
    for atom in rc.read_atoms(path):
        if atom["name"].upper() != "CA":
            continue
        letter = THREE_TO_ONE.get(atom["residue"])
        if letter is None:
            continue
        if first_chain is None:
            first_chain = atom["chain"]
        if atom["chain"] != first_chain:
            continue
        key = (atom["chain"], atom["resseq"])
        if key not in out:
            out[key] = (np.array(atom["xyz"], dtype=float), letter)
    return out, first_chain


def kabsch(mobile, fixed):
    """Rotation and translation putting mobile onto fixed, plus the RMSD."""
    mc, fc = mobile.mean(axis=0), fixed.mean(axis=0)
    m, f = mobile - mc, fixed - fc
    u, s, vt = np.linalg.svd(m.T @ f)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    correction = np.diag([1.0, 1.0, d])
    rotation = vt.T @ correction @ u.T
    moved = (rotation @ m.T).T
    rmsd = math.sqrt(float(((moved - f) ** 2).sum() / len(m)))
    return rotation, fc - (rotation @ mc), rmsd


def superpose(apo_path, holo_path, holo_chain=None):
    """Superpose holo onto apo by matching residue numbers.

    Structures of the same protein deposited by different groups almost
    always share the UniProt based numbering, so matching on residue
    number is reliable here and avoids pulling in an aligner. The
    identity of the matched residues is checked afterwards, and a pair
    whose matched residues disagree is dropped rather than forced.
    """
    apo_ca, apo_chain = ca_by_residue(apo_path)
    holo_ca, holo_chain = ca_by_residue(holo_path, chain=holo_chain)
    shared = sorted(set(k[1] for k in apo_ca) & set(k[1] for k in holo_ca))
    if len(shared) < MIN_MATCHED_CA:
        return None, "only %d residue numbers in common" % len(shared)

    apo_pts, holo_pts, same = [], [], 0
    for resseq in shared:
        a = next(v for k, v in apo_ca.items() if k[1] == resseq)
        h = next(v for k, v in holo_ca.items() if k[1] == resseq)
        apo_pts.append(a[0])
        holo_pts.append(h[0])
        if a[1] == h[1]:
            same = same + 1
    identity = same / len(shared)
    if identity < MIN_IDENTITY:
        return None, "sequence identity %.2f over %d matched residues" % (
            identity, len(shared))

    rotation, translation, rmsd = kabsch(np.array(holo_pts), np.array(apo_pts))
    if rmsd > MAX_SUPERPOSE_RMSD:
        return None, "superposition RMSD %.2f A" % rmsd
    return {"rotation": rotation, "translation": translation, "rmsd": rmsd,
            "matched": len(shared), "identity": identity,
            "apo_chain": apo_chain, "holo_chain": holo_chain}, None


def transform(atoms, rotation, translation):
    """A copy of these atoms moved into the other structure's frame."""
    moved = []
    for atom in atoms:
        xyz = rotation @ np.array(atom["xyz"], dtype=float) + translation
        copy = dict(atom)
        copy["xyz"] = (float(xyz[0]), float(xyz[1]), float(xyz[2]))
        moved.append(copy)
    return moved


def write_pdb(atoms, path):
    """Write atoms back out so the rest of the pipeline can read them."""
    with open(path, "w") as f:
        for i, a in enumerate(atoms, start=1):
            f.write("HETATM%5d %-4s %-3s %1s%4s    %8.3f%8.3f%8.3f"
                    "  1.00  0.00          %2s\n"
                    % (i, a["name"][:4], a["residue"][:3], a["chain"] or "A",
                       str(a["resseq"])[:4], a["xyz"][0], a["xyz"][1],
                       a["xyz"][2], a["element"][:2]))


def ligand_site(ligand, receptor_path):
    """Which copy of the ligand to use, and which chain it is bound to.

    The chain cannot be "whichever came first in the file". A crystal
    with several protein copies may model the ligand in only one of
    them, and measuring it against a different copy reads as an empty
    site, which silently invents control pairs. So the ligand is
    located first and the chain is read off it.
    """
    atoms = read_atoms_cached(receptor_path)
    chains = {}
    for atom in atoms:
        chains.setdefault(atom["chain"], []).append(atom["xyz"])
    for chain in list(chains):
        chains[chain] = np.array(chains[chain], dtype=float)

    copies = {}
    for atom in ligand:
        copies.setdefault((atom["chain"], atom["resseq"]), []).append(atom)

    best = None
    for key in sorted(copies):
        pts = np.array([a["xyz"] for a in copies[key]], dtype=float)
        for chain, protein in chains.items():
            d = float(np.min(np.linalg.norm(
                protein[:, None, :] - pts[None, :, :], axis=2)))
            if best is None or d < best[2]:
                best = (key, chain, d)
    if best is None:
        first = sorted(copies)[0]
        return copies[first], None, None
    return copies[best[0]], best[1], best[2]


_atom_cache = {}


def read_atoms_cached(path):
    """read_atoms is called repeatedly per pair; the file does not change."""
    if path not in _atom_cache:
        _atom_cache[path] = rc.read_atoms(path)
    return _atom_cache[path]


def check(pair, cache, work):
    """Everything for one pair that does not involve docking."""
    out = dict(pair)
    apo_path = download(pair["apo"], cache)
    holo_path = download(pair["holo"], cache)

    ligand = rc.read_atoms(holo_path, want_hetatm=True, resname=pair["ligand"])
    if len(ligand) == 0:
        out["kept"] = False
        out["reason"] = "ligand %s not found in %s" % (pair["ligand"], pair["holo"])
        return out
    # One copy only. A ligand present twice is two sites, and the second
    # copy would drag the centroid into the space between them. Which
    # copy, and which chain it is bound to, is decided by where the
    # ligand actually sits rather than by file order.
    ligand, holo_chain, contact = ligand_site(ligand, holo_path)
    out["ligand_chain"] = ligand[0]["chain"]
    out["holo_chain"] = holo_chain
    out["holo_closest_protein_contact"] = (
        None if contact is None else round(contact, 3))

    fit, why = superpose(apo_path, holo_path, holo_chain=holo_chain)
    if fit is None:
        out["kept"] = False
        out["reason"] = why
        return out
    out["superposition"] = {"rmsd": round(fit["rmsd"], 3),
                            "matched_ca": fit["matched"],
                            "identity": round(fit["identity"], 4),
                            "apo_chain": fit["apo_chain"],
                            "holo_chain": fit["holo_chain"]}
    out["ligand_atoms_modelled"] = len(ligand)

    work = pathlib.Path(work)
    work.mkdir(parents=True, exist_ok=True)
    holo_lig = str(work / ("%s_%s_holo.pdb" % (pair["holo"], pair["ligand"])))
    apo_lig = str(work / ("%s_%s_in_%s.pdb" % (pair["holo"], pair["ligand"], pair["apo"])))
    write_pdb(ligand, holo_lig)
    moved = transform(ligand, fit["rotation"], fit["translation"])
    write_pdb(moved, apo_lig)

    # Rule 6: nothing but protein may sit in the apo site.
    centroid = np.mean([a["xyz"] for a in moved], axis=0)
    intruders = []
    for atom in rc.read_atoms(apo_path, want_hetatm=True):
        if atom["residue"] in rc.NOT_A_LIGAND:
            continue
        if np.linalg.norm(np.array(atom["xyz"]) - centroid) <= APO_CLEAR_RADIUS:
            intruders.append(atom["residue"])
    if len(intruders) > 0:
        out["kept"] = False
        out["reason"] = "apo site occupied by %s" % ",".join(sorted(set(intruders)))
        return out

    holo_occ = rc.check(holo_path, holo_lig, receptor_chain=fit["holo_chain"])
    apo_occ = rc.check(apo_path, apo_lig, receptor_chain=fit["apo_chain"])
    for name, result in (("holo", holo_occ), ("apo", apo_occ)):
        out["occlusion_" + name] = {
            "verdict": result["verdict"],
            "clashing_atoms": result["clashing_atoms"],
            "ligand_atoms": result["ligand_atoms"],
            "backbone_clashes": result["backbone_clashes"],
            "worst_overlap": round(result["worst_overlap"], 3),
            "worst_contact": result["worst_contact"],
        }
    out["box_center_holo"] = [round(float(x), 3) for x in
                              np.mean([a["xyz"] for a in ligand], axis=0)]
    out["box_center_apo"] = [round(float(x), 3) for x in centroid]
    out["ligand_pdb_holo"] = holo_lig
    out["ligand_pdb_apo"] = apo_lig
    out["receptor_holo"] = holo_path
    out["receptor_apo"] = apo_path
    out["kept"] = True
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--candidates", default="candidates.json")
    p.add_argument("--out", default="pairs.json")
    p.add_argument("--cache", default="structures")
    p.add_argument("--work", default="sites")
    a = p.parse_args()

    candidates = json.load(open(a.candidates))["pairs"]
    results = []
    for pair in candidates:
        try:
            r = check(pair, a.cache, a.work)
        except Exception as e:
            r = dict(pair)
            r["kept"] = False
            r["reason"] = "%s: %s" % (type(e).__name__, e)
        results.append(r)
        if r["kept"] == True:
            print("keep  %-8s apo %s holo %s %s  apo site: %s, %d/%d atoms clash"
                  % (r["accession"], r["apo"], r["holo"], r["ligand"],
                     r["occlusion_apo"]["verdict"],
                     r["occlusion_apo"]["clashing_atoms"],
                     r["occlusion_apo"]["ligand_atoms"]), flush=True)
        else:
            print("drop  %-8s %s/%s  %s"
                  % (r["accession"], r["apo"], r["holo"], r["reason"]), flush=True)

    kept = [r for r in results if r["kept"] == True]
    with open(a.out, "w") as f:
        json.dump({"kept": len(kept), "checked": len(results),
                   "pairs": results}, f, indent=2)
    print("\n%d of %d pairs kept, written to %s" % (len(kept), len(results), a.out))


if __name__ == "__main__":
    main()
