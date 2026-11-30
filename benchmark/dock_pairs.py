"""Dock the native ligand and a shared decoy set into both receptors.

One pair at a time. Everything except the receptor is held identical:
the same native file, the same decoy files, the same box size, the same
exhaustiveness, the same seed, the same scoring function. The box moves
to each receptor's own copy of the site, because that is where the site
is, and that is the only thing allowed to differ.

  python dock_pairs.py --pairs pairs.json --out results.json --n 200
"""

import argparse
import json
import os
import pathlib
import random
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from dockcheck import decoys as dk
from dockcheck import receptor as rc
from dockcheck.control import run_control
from dockcheck.prepare import embed, heavy_atoms, to_pdbqt
from dockcheck.salts import collapse_to_parents

import check_pairs as cp

MK = os.path.join(os.path.dirname(sys.executable), "mk_prepare_receptor.py")
NEAR_SITE = 8.0   # how close a residue has to be to the site to matter


def chain_of(path):
    """The chain check_pairs.py superposed on: the first one in the file."""
    _, chain = cp.ca_by_residue(path)
    return chain


def receptor_pdbqt(pdb_path, chain, centre, work):
    """Prepare one rigid receptor, and say what preparing it cost.

    Meeko refuses residues it has no template for, which in practice
    means chain termini and residues with atoms missing. Dropping those
    is fine when they are nowhere near the site and not fine when they
    are, so the ones that went are checked against the site rather than
    trusted.
    """
    work = pathlib.Path(work)
    work.mkdir(parents=True, exist_ok=True)
    stem = pathlib.Path(pdb_path).stem
    one_chain = work / ("%s_%s.pdb" % (stem, chain))
    out_base = work / ("%s_%s" % (stem, chain))
    pdbqt = pathlib.Path(str(out_base) + ".pdbqt")

    kept = [l for l in open(pdb_path)
            if l.startswith("ATOM") and l[21] == chain]
    one_chain.write_text("".join(kept) + "END\n")

    if pdbqt.exists() == False or pdbqt.stat().st_size == 0:
        subprocess.run(
            [sys.executable, MK, "--read_pdb", str(one_chain),
             "-o", str(out_base), "-p", "-a", "--default_altloc", "A"],
            check=True, capture_output=True, text=True)

    # Which residues near the site survived preparation.
    centre = np.array(centre, dtype=float)
    before, after = set(), set()
    for atom in rc.read_atoms(str(one_chain)):
        if np.linalg.norm(np.array(atom["xyz"]) - centre) <= NEAR_SITE:
            before.add(atom["resseq"])
    for line in open(pdbqt):
        if line.startswith("ATOM") == False and line.startswith("HETATM") == False:
            continue
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        if np.linalg.norm(np.array(xyz) - centre) <= NEAR_SITE:
            after.add(line[22:26].strip())
    lost = sorted(before - after)
    return str(pdbqt), {"residues_near_site": len(before),
                        "lost_near_site": lost}


def native_pdbqt(smiles, name, work, seed):
    """The native ligand, prepared exactly the way the decoys are.

    From SMILES rather than from the crystal coordinates on purpose.
    The crystal pose is the answer, and handing it to the docking
    program as a starting point would be marking its own homework. This
    gives the native the same standing as every decoy: a generated
    conformer and nothing else.
    """
    work = pathlib.Path(work)
    work.mkdir(parents=True, exist_ok=True)
    path = work / ("%s.pdbqt" % name)
    mol, why = embed(smiles, seed=seed)
    if mol is None:
        return None, None, why
    if path.exists() == False:
        ok, why = to_pdbqt(mol, str(path))
        if ok == False:
            return None, None, why
    return str(path), heavy_atoms(mol), None


def decoy_set(native_heavy, n, tolerance, pool_csv, cache, seed):
    """A size matched decoy set, drawn from one cached pool and cache.

    The pool is fetched once and the prepared ligands are kept, so two
    pairs whose natives are a similar size share the work rather than
    repeating it. Which molecules are drawn is still decided by the
    seeded shuffle, the same way dock-check does it.
    """
    pool_csv = pathlib.Path(pool_csv)
    if pool_csv.exists() == False:
        rows = dk.fetch_pool(150.0, 600.0 + dk.SALT_ALLOWANCE)
        pool_csv.parent.mkdir(parents=True, exist_ok=True)
        dk.write_pool(rows, str(pool_csv))
    import csv
    rows = list(csv.DictReader(open(pool_csv)))
    random.Random(seed).shuffle(rows)
    rows, _, _ = collapse_to_parents(rows)

    cache = pathlib.Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    index_path = cache / "heavy.json"
    index = json.load(open(index_path)) if index_path.exists() else {}

    lo, hi = dk.size_window(native_heavy, tolerance)
    kept, failed = [], 0
    for r in rows:
        if len(kept) >= n:
            break
        path = cache / (r["id"] + ".pdbqt")
        heavy = index.get(r["id"])
        if heavy == "failed":
            continue
        if heavy is None:
            mol, why = embed(r["smiles"], seed=seed)
            if mol is None:
                index[r["id"]] = "failed"
                failed = failed + 1
                continue
            heavy = heavy_atoms(mol)
            ok, why = to_pdbqt(mol, str(path))
            if ok == False:
                index[r["id"]] = "failed"
                failed = failed + 1
                continue
            index[r["id"]] = heavy
        if heavy < lo or heavy > hi:
            continue
        if path.exists() == False:
            continue
        kept.append({"id": r["id"], "pdbqt": str(path), "heavy": heavy})
    json.dump(index, open(index_path, "w"))
    return kept, {"window": [lo, hi], "prepared": len(kept), "failed": failed}


def one_pair(pair, a):
    """Both halves of one pair. Returns the row for the results table."""
    out = {"accession": pair["accession"], "apo": pair["apo"],
           "holo": pair["holo"], "ligand": pair["ligand"],
           "ligand_heavy": pair["ligand_heavy"],
           "occlusion_apo": pair["occlusion_apo"],
           "occlusion_holo": pair["occlusion_holo"]}

    native, heavy, why = native_pdbqt(
        pair["ligand_smiles"], "%s_%s" % (pair["holo"], pair["ligand"]),
        os.path.join(a.work, "natives"), a.seed)
    if native is None:
        out["ran"] = False
        out["reason"] = "could not prepare the native ligand: %s" % why
        return out
    out["native_heavy_prepared"] = heavy

    decoys, info = decoy_set(heavy, a.n, a.tolerance,
                             os.path.join(a.work, "pool.csv"),
                             os.path.join(a.work, "decoys"), a.seed)
    out["decoys"] = info
    if len(decoys) < a.min_decoys:
        out["ran"] = False
        out["reason"] = "only %d decoys in the size window" % len(decoys)
        return out

    for side in ("holo", "apo"):
        pdb = pair["receptor_" + side]
        centre = pair["box_center_" + side]
        chain = chain_of(pdb)
        receptor, prep = receptor_pdbqt(pdb, chain, centre,
                                        os.path.join(a.work, "receptors"))
        out["prep_" + side] = prep
        print("  %s %s chain %s, %d decoys, box %s"
              % (side, pair[side], chain, len(decoys),
                 [round(x, 1) for x in centre]), flush=True)
        result = run_control(
            [{"id": pair["ligand"], "pdbqt": native, "heavy": heavy}],
            decoys, receptor, centre, [a.size] * 3,
            a.exhaustiveness, a.seed, a.scoring, progress=50)
        native_row = result["natives"][0]
        out["pct_" + side] = native_row["percentile"]
        out["score_" + side] = native_row["score"]
        out["rho_" + side] = (result["size_bias"] or {}).get("rho")
        out["decoy_median_" + side] = result["decoy_median"]
        out["n_decoys_" + side] = result["n_decoys"]
        out["minutes_" + side] = round(result["minutes"], 1)
        print("    native %s at the %.1fth percentile of %d decoys, "
              "rho %s, %.1f min"
              % (pair["ligand"], native_row["percentile"], result["n_decoys"],
                 "%.2f" % out["rho_" + side] if out["rho_" + side] is not None
                 else "n/a", result["minutes"]), flush=True)

    out["drop"] = out["pct_holo"] - out["pct_apo"]
    out["ran"] = True
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--pairs", default="pilot_pairs.json")
    p.add_argument("--out", default="results.json")
    p.add_argument("--work", default="docking")
    p.add_argument("--limit", type=int, default=None,
                   help="only the first N kept pairs")
    p.add_argument("--n", type=int, default=200, help="decoys per pair")
    p.add_argument("--tolerance", type=int, default=6)
    p.add_argument("--min-decoys", type=int, default=25,
                   help="below this a percentile means too little to report")
    p.add_argument("--size", type=float, default=24.0)
    p.add_argument("--exhaustiveness", type=int, default=8)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--scoring", default="vina")
    a = p.parse_args()

    pairs = [x for x in json.load(open(a.pairs))["pairs"] if x["kept"] == True]
    if a.limit is not None:
        pairs = pairs[:a.limit]
    print("%d pairs, %d decoys each, %s, exhaustiveness %d, seed %d"
          % (len(pairs), a.n, a.scoring, a.exhaustiveness, a.seed), flush=True)

    started = time.time()
    rows = []
    for i, pair in enumerate(pairs, start=1):
        print("\n[%d/%d] %s  apo %s  holo %s  %s"
              % (i, len(pairs), pair["accession"], pair["apo"], pair["holo"],
                 pair["ligand"]), flush=True)
        try:
            row = one_pair(pair, a)
        except Exception as e:
            row = {"accession": pair["accession"], "apo": pair["apo"],
                   "holo": pair["holo"], "ligand": pair["ligand"],
                   "ran": False, "reason": "%s: %s" % (type(e).__name__, e)}
            print("  failed: %s" % row["reason"], flush=True)
        rows.append(row)
        # Written after every pair, so a run that dies overnight keeps
        # what it already measured.
        with open(a.out, "w") as f:
            json.dump({"settings": {"n": a.n, "size": a.size,
                                    "exhaustiveness": a.exhaustiveness,
                                    "seed": a.seed, "scoring": a.scoring,
                                    "tolerance": a.tolerance},
                       "minutes": round((time.time() - started) / 60.0, 1),
                       "pairs": rows}, f, indent=2)

    ran = [r for r in rows if r.get("ran") == True]
    print("\n%d of %d pairs ran, %.1f min, written to %s"
          % (len(ran), len(rows), (time.time() - started) / 60.0, a.out))
    if len(ran) > 0:
        print("\n%-9s %-5s %-5s %-4s %7s %7s %7s"
              % ("protein", "apo", "holo", "lig", "pct_apo", "pct_holo", "drop"))
        for r in ran:
            print("%-9s %-5s %-5s %-4s %7.1f %7.1f %7.1f"
                  % (r["accession"], r["apo"], r["holo"], r["ligand"],
                     r["pct_apo"], r["pct_holo"], r["drop"]))


if __name__ == "__main__":
    main()
