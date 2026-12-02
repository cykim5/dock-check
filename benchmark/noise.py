"""How much does the answer move when only the seed changes?

Takes one pair, holds everything fixed, and runs the whole measurement
several times under different random seeds. The same receptors, the
same native, the same decoy files, the same box, the same
exhaustiveness. Nothing differs but the seed, so every bit of spread in
the result is the docking program's own search noise.

The number that matters is the spread of `drop`. A drop smaller than
that is a reroll, not a finding.

  python noise.py --pairs pilot_pairs.json --pair O92956 --seeds 1 2 3 4
"""

import argparse
import json
import os
import pathlib
import statistics
import sys
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from dockcheck.control import dock_one, percentile_of

import dock_pairs as dp


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--pairs", default="pilot_pairs.json")
    p.add_argument("--pair", required=True, help="UniProt accession")
    p.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3, 4])
    p.add_argument("--n", type=int, default=50, help="decoys held fixed")
    p.add_argument("--out", default="noise.json")
    p.add_argument("--work", default="docking")
    p.add_argument("--tolerance", type=int, default=6)
    p.add_argument("--size", type=float, default=24.0)
    p.add_argument("--exhaustiveness", type=int, default=8)
    p.add_argument("--scoring", default="vina")
    p.add_argument("--min-decoys", type=int, default=25)
    a = p.parse_args()

    pairs = [x for x in json.load(open(a.pairs))["pairs"]
             if x["kept"] == True and x["accession"] == a.pair]
    if len(pairs) != 1:
        sys.exit("expected one pair for %s, found %d" % (a.pair, len(pairs)))
    pair = pairs[0]

    # Prepared once, under the pilot's own seed, and then never touched
    # again. The conformers are part of what is being held fixed.
    native, heavy, why = dp.native_pdbqt(
        pair["ligand_smiles"], "%s_%s" % (pair["holo"], pair["ligand"]),
        os.path.join(a.work, "natives"), 42)
    if native is None:
        sys.exit("could not prepare the native: %s" % why)
    decoys, info = dp.decoy_set(heavy, a.n, a.tolerance,
                                os.path.join(a.work, "pool.csv"),
                                os.path.join(a.work, "decoys"), 42)
    print("%s %s, %d heavy, %d decoys held fixed, seeds %s"
          % (pair["accession"], pair["ligand"], heavy, len(decoys),
             ", ".join(str(s) for s in a.seeds)), flush=True)

    receptors = {}
    for side in ("holo", "apo"):
        path, prep = dp.receptor_pdbqt(
            pair["receptor_" + side], dp.chain_of(pair["receptor_" + side]),
            pair["box_center_" + side], os.path.join(a.work, "receptors"))
        receptors[side] = path

    started = time.time()
    runs = []
    for seed in a.seeds:
        row = {"seed": seed}
        for side in ("holo", "apo"):
            centre = pair["box_center_" + side]
            scores = []
            for d in decoys:
                try:
                    scores.append(dock_one(d["pdbqt"], receptors[side], centre,
                                           [a.size] * 3, a.exhaustiveness,
                                           seed, a.scoring))
                except Exception:
                    continue
            native_score = dock_one(native, receptors[side], centre,
                                    [a.size] * 3, a.exhaustiveness, seed,
                                    a.scoring)
            row["pct_" + side] = percentile_of(native_score, scores)
            row["score_" + side] = native_score
            row["n_" + side] = len(scores)
        row["drop"] = row["pct_holo"] - row["pct_apo"]
        runs.append(row)
        print("  seed %-3d holo %5.1f  apo %5.1f  drop %+6.1f   (%.0f min)"
              % (seed, row["pct_holo"], row["pct_apo"], row["drop"],
                 (time.time() - started) / 60.0), flush=True)
        with open(a.out, "w") as f:
            json.dump({"pair": pair["accession"], "ligand": pair["ligand"],
                       "apo": pair["apo"], "holo": pair["holo"],
                       "n_decoys": len(decoys), "runs": runs}, f, indent=2)

    if len(runs) >= 2:
        drops = [r["drop"] for r in runs]
        holo = [r["pct_holo"] for r in runs]
        apo = [r["pct_apo"] for r in runs]
        summary = {
            "drop_mean": statistics.mean(drops),
            "drop_sd": statistics.stdev(drops),
            "drop_range": [min(drops), max(drops)],
            "pct_holo_sd": statistics.stdev(holo),
            "pct_apo_sd": statistics.stdev(apo),
            "native_score_sd_holo": statistics.stdev(
                [r["score_holo"] for r in runs]),
            "native_score_sd_apo": statistics.stdev(
                [r["score_apo"] for r in runs]),
        }
        with open(a.out, "w") as f:
            json.dump({"pair": pair["accession"], "ligand": pair["ligand"],
                       "apo": pair["apo"], "holo": pair["holo"],
                       "n_decoys": len(decoys), "runs": runs,
                       "summary": summary}, f, indent=2)
        print("\nseed to seed, nothing else changed:")
        print("  drop      mean %+.1f, sd %.1f, range %+.1f to %+.1f"
              % (summary["drop_mean"], summary["drop_sd"],
                 summary["drop_range"][0], summary["drop_range"][1]))
        print("  pct_holo  sd %.1f points" % summary["pct_holo_sd"])
        print("  pct_apo   sd %.1f points" % summary["pct_apo_sd"])
        print("  native score sd %.2f (holo) %.2f (apo) kcal/mol"
              % (summary["native_score_sd_holo"],
                 summary["native_score_sd_apo"]))
        print("\n%.0f minutes" % ((time.time() - started) / 60.0))


if __name__ == "__main__":
    main()
