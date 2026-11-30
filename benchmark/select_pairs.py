"""Pick apo and holo structures of the same protein, by rule.

The rules are in PROTOCOL.md and were fixed before anything was docked.
Nothing here looks at a docking result, so a pair cannot be selected or
dropped on the strength of how it turned out.

What this does not do is decide whether a pair is any good. It emits
candidates. check_pairs.py superposes them and applies the rules that
need coordinates.

  python select_pairs.py --want 25 --out candidates.json
"""

import argparse
import json
import sys
import time
import urllib.error
import urllib.request

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
GRAPHQL = "https://data.rcsb.org/graphql"

# Rule 4: drug sized. Below this is a fragment or an ion, above it is a
# peptide or a cofactor polymer, and neither is what a screen ranks.
LIGAND_MIN_HEAVY = 15
LIGAND_MAX_HEAVY = 45

# Rule 3.
MAX_RESOLUTION = 2.5

# Rule 5. Solvent, buffer and cryoprotectant, same list the receptor
# check uses, so the two agree on what counts as a ligand.
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1]))
from dockcheck.receptor import NOT_A_LIGAND, MODIFIED_RESIDUES


class ApiError(Exception):
    """A query the server understood and rejected. Retrying will not help."""


def _post(url, payload, tries=4):
    """POST some JSON, retrying on the transient failures these APIs give."""
    body = json.dumps(payload).encode()
    for attempt in range(tries):
        try:
            req = urllib.request.Request(
                url, data=body, headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=90) as r:
                # No hits comes back as 204 with an empty body, which is an
                # answer, not a failure. urllib does not raise on it.
                body = r.read()
                if r.status == 204 or len(body.strip()) == 0:
                    return None
                out = json.loads(body)
                if isinstance(out, dict) and out.get("errors") is not None:
                    raise ApiError("%s said: %s"
                                       % (url, out["errors"][0].get("message")))
                return out
        except ApiError:
            raise
        except urllib.error.HTTPError as e:
            if e.code == 204:
                return None
            if e.code < 500 and e.code != 429:
                raise
        except Exception:
            pass
        time.sleep(2 ** attempt)
    raise RuntimeError("gave up on %s" % url)


def _term(attribute, operator, value):
    return {"type": "terminal", "service": "text",
            "parameters": {"attribute": attribute, "operator": operator,
                           "value": value}}


def _search(nodes, return_type, start, rows):
    payload = {
        "query": {"type": "group", "logical_operator": "and", "nodes": nodes},
        "return_type": return_type,
        "request_options": {"paginate": {"start": start, "rows": rows},
                            "results_content_type": ["experimental"]},
    }
    return _post(SEARCH, payload)


COMMON = [
    _term("exptl.method", "exact_match", "X-RAY DIFFRACTION"),
    _term("rcsb_entry_info.resolution_combined", "less_or_equal", MAX_RESOLUTION),
    # One protein entity keeps the superposition and the site definition
    # unambiguous. A complex is a different experiment.
    _term("rcsb_entry_info.polymer_entity_count_protein", "equals", 1),
]


def apo_entities(start, rows):
    """Entities from structures carrying no non-polymer entity at all.

    Stricter than rule 6 needs. A structure with a stray glycerol might
    still have an empty site, but proving that costs a download, and
    there are twenty thousand of these to choose from.
    """
    nodes = COMMON + [_term("rcsb_entry_info.nonpolymer_entity_count", "equals", 0)]
    return _search(nodes, "polymer_entity", start, rows)


def holo_entries(accession):
    """Entries for one accession that do carry a non-polymer entity."""
    nodes = COMMON + [
        _term("rcsb_entry_info.nonpolymer_entity_count", "greater", 0),
        _term("rcsb_polymer_entity_container_identifiers."
              "reference_sequence_identifiers.database_accession",
              "exact_match", accession),
    ]
    r = _search(nodes, "entry", 0, 25)
    if r is None:
        return []
    return [i["identifier"] for i in r["result_set"]]


def accessions_of(entity_ids):
    """UniProt accession and length for a batch of polymer entities."""
    q = """query($ids:[String!]!){ polymer_entities(entity_ids:$ids){
             rcsb_id
             entity_poly{ rcsb_sample_sequence_length }
             rcsb_polymer_entity_container_identifiers{
               reference_sequence_identifiers{ database_accession database_name }}}}"""
    data = _post(GRAPHQL, {"query": q, "variables": {"ids": entity_ids}})
    out = {}
    for e in (data.get("data", {}).get("polymer_entities") or []):
        if e is None:
            continue
        ids = e["rcsb_polymer_entity_container_identifiers"]
        refs = ids.get("reference_sequence_identifiers") or []
        acc = [x["database_accession"] for x in refs
               if x["database_name"] == "UniProt"]
        if len(acc) != 1:
            continue
        length = (e.get("entity_poly") or {}).get("rcsb_sample_sequence_length")
        out[e["rcsb_id"]] = (acc[0], length)
    return out


def ligands_of(pdb_ids):
    """Non-polymer components per entry, with heavy atom counts.

    Returns {pdb_id: [(comp_id, heavy_atoms), ...]} keeping only the
    components that could be somebody's native ligand.
    """
    q = """query($ids:[String!]!){ entries(entry_ids:$ids){
             rcsb_id
             nonpolymer_entities{
               nonpolymer_comp{ chem_comp{ id formula_weight }
                                rcsb_chem_comp_descriptor{ SMILES } }
               rcsb_nonpolymer_entity_container_identifiers{ nonpolymer_comp_id } }}}"""
    data = _post(GRAPHQL, {"query": q, "variables": {"ids": pdb_ids}})
    out = {}
    for e in (data.get("data", {}).get("entries") or []):
        if e is None:
            continue
        found = []
        for ne in (e.get("nonpolymer_entities") or []):
            comp = (ne.get("rcsb_nonpolymer_entity_container_identifiers")
                    or {}).get("nonpolymer_comp_id")
            if comp is None:
                continue
            if comp in NOT_A_LIGAND or comp in MODIFIED_RESIDUES:
                continue
            smiles = None
            nc = ne.get("nonpolymer_comp") or {}
            desc = nc.get("rcsb_chem_comp_descriptor") or {}
            smiles = desc.get("SMILES")
            heavy = heavy_atoms_from_smiles(smiles)
            if heavy is None:
                continue
            if heavy < LIGAND_MIN_HEAVY or heavy > LIGAND_MAX_HEAVY:
                continue
            found.append((comp, heavy, smiles))
        out[e["rcsb_id"]] = found
    return out


def heavy_atoms_from_smiles(smiles):
    """Heavy atom count, or None when the SMILES will not parse.

    Counted from the chemistry rather than from the deposited
    coordinates, because a disordered ligand is modelled with atoms
    missing and the count has to describe the molecule.
    """
    if smiles is None or smiles == "":
        return None
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return mol.GetNumHeavyAtoms()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--want", type=int, default=25,
                   help="how many candidate pairs to emit")
    p.add_argument("--scan", type=int, default=4000,
                   help="how many apo entities to draw accessions from")
    p.add_argument("--out", default="candidates.json")
    a = p.parse_args()

    # Draw the pool of proteins that have a strict apo structure.
    print("scanning apo entities", flush=True)
    apo_by_acc = {}
    start, page = 0, 200
    while start < a.scan:
        r = apo_entities(start, page)
        if r is None or len(r.get("result_set", [])) == 0:
            break
        ids = [i["identifier"] for i in r["result_set"]]
        for ent, (acc, length) in accessions_of(ids).items():
            # Keep the first apo entry seen for each protein. Which one
            # it is does not matter: every one of them satisfies the
            # same rules.
            if acc not in apo_by_acc:
                apo_by_acc[acc] = (ent.split("_")[0], length)
        start += page
        print("  %d entities, %d distinct proteins" % (start, len(apo_by_acc)),
              flush=True)

    # Rule: walk the accessions in alphabetical order. Arbitrary with
    # respect to the outcome, which is what makes it a draw.
    pairs = []
    for acc in sorted(apo_by_acc):
        if len(pairs) >= a.want:
            break
        apo_pdb, apo_len = apo_by_acc[acc]
        try:
            entries = holo_entries(acc)
        except Exception as e:
            print("  %s: search failed, %s" % (acc, e), flush=True)
            continue
        entries = [e for e in entries if e != apo_pdb]
        if len(entries) == 0:
            continue
        try:
            ligs = ligands_of(entries[:10])
        except Exception as e:
            print("  %s: ligand lookup failed, %s" % (acc, e), flush=True)
            continue
        for pdb in entries[:10]:
            found = ligs.get(pdb) or []
            if len(found) != 1:
                # More than one drug sized ligand means the site is
                # ambiguous without looking at coordinates. Skip it
                # rather than guess.
                continue
            comp, heavy, smiles = found[0]
            pairs.append({"accession": acc, "apo": apo_pdb, "holo": pdb,
                          "ligand": comp, "ligand_heavy": heavy,
                          "ligand_smiles": smiles, "apo_length": apo_len})
            print("  %-8s apo %s  holo %s  %s (%d heavy)"
                  % (acc, apo_pdb, pdb, comp, heavy), flush=True)
            break

    with open(a.out, "w") as f:
        json.dump({"rules": {"max_resolution": MAX_RESOLUTION,
                             "ligand_heavy": [LIGAND_MIN_HEAVY, LIGAND_MAX_HEAVY]},
                   "scanned_entities": start,
                   "proteins_with_apo": len(apo_by_acc),
                   "pairs": pairs}, f, indent=2)
    print("\n%d candidate pairs written to %s" % (len(pairs), a.out))


if __name__ == "__main__":
    main()
