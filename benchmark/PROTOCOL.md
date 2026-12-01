# Does the receptor decide the control?

Written before any docking was run. Nothing below was changed after seeing a result. Changes, if any, are recorded at the bottom with the date and the reason.

## The question

On UXS1 a docking control failed, four repairs each helped and none fixed it, and the cause turned out to be the receptor. The structure had been solved with the substrate site empty and an arginine had relaxed into it. Swapping to a structure solved with the ligand in place moved the substrate from the 58th percentile to the 88th and collapsed the correlation between score and molecular size from rho -0.67 to +0.11.

That is one protein. This asks whether it is a rule.

## Hypothesis

**H1.** For the same protein, the same native ligand and identical docking settings, the native ligand ranks lower against size matched decoys when docked into a structure solved without it than into one solved with it.

**H2.** The size of that drop tracks how much of the receptor sits in the ligand's volume. Pairs where backbone occupies the site drop further than pairs where only side chains do.

**H3.** The drop is larger for ligands carrying formal charge at pH 7.4 than for neutral ligands.

H1 is the claim. H2 and H3 are the mechanism and are secondary.

## What would falsify this

If apo and holo percentiles are not distinguishable across the set, then the UXS1 result was idiosyncratic, the receptor is not a general explanation for failing controls, and the receptor check in this tool is nice to have rather than important. That is a publishable answer and it is the one this is set up to be able to return.

## Selecting the pairs

Pairs are selected by rule. No protein is chosen by hand, and no pair is dropped after its result is known.

A pair qualifies when all of the following hold.

| # | Rule | Why |
| --- | --- | --- |
| 1 | Both entries are X-ray structures of the same UniProt accession | Same protein, so conformation is the only variable |
| 2 | Sequence identity between the two chains is at least 95 percent | Excludes homologues and heavily engineered mutants |
| 3 | Both resolutions are 2.5 A or better | Side chain positions are resolved |
| 4 | The holo entry carries one non-solvent ligand of 15 to 45 heavy atoms | Drug sized. The lower bound excludes fragments and ions, the upper bound excludes peptides and cofactor polymers |
| 5 | That ligand is not in the solvent and buffer list used by `dockcheck.receptor` | A glycerol is not a native ligand |
| 6 | After superposition, the apo entry has no non-solvent atom within 5 A of the holo ligand centroid | This is what apo has to mean. A different ligand in the same site is not an empty site |
| 7 | Superposition RMSD over matched Ca atoms is 2.0 A or better | The two structures are alignable, so the transferred ligand position is meaningful |

Candidate accessions are taken in alphabetical order of UniProt accession from those that satisfy every rule. Alphabetical order is arbitrary with respect to the outcome, which is the point: it is a draw, not a selection.

Target set size is 25 pairs. The pilot is the first 3.

## Procedure, identical for both members of a pair

1. Superpose the apo chain onto the holo chain on matched Ca atoms.
2. Transform the holo ligand's coordinates into the apo frame. The ligand is never re-posed or minimised. It is placed where the crystal says it goes.
3. Run `dockcheck receptor` on each structure against that ligand position, recording the clash count, the worst overlap, whether backbone is involved, and the verdict.
4. Build one decoy set, size matched to the native ligand, with `dockcheck decoys`. The same decoy set is used for both members of the pair.
5. Dock the native ligand and every decoy into both receptors. The box is centred on the native ligand's centroid in that receptor's own frame, with the same size, exhaustiveness, seed and scoring function throughout.
6. Record the native ligand's percentile against the decoys and the Spearman correlation between score and heavy atom count.

Everything except the receptor is held constant inside a pair. That is the whole design.

## Measurements

| Name | Definition |
| --- | --- |
| `pct_holo` | Native ligand percentile against the decoys, holo receptor |
| `pct_apo` | The same, apo receptor |
| `drop` | `pct_holo - pct_apo`. Positive means the apo structure ranks the native ligand worse |
| `rho_holo`, `rho_apo` | Spearman correlation between docking score and heavy atom count across the decoys |
| `occlusion` | Clashing atoms, worst overlap, backbone involvement and verdict, from `dockcheck receptor` |
| `charge` | Formal charge of the native ligand at pH 7.4, from its protonated structure |

## Analysis, fixed in advance

- **Primary.** Median `drop` across the set, with a Wilcoxon signed rank test against zero. H1 is supported if the median drop is positive and the test rejects at p < 0.05.
- **Secondary, H2.** Compare `drop` between pairs whose apo verdict is `backbone` and pairs whose verdict is `side-chain` or `clear`. Mann-Whitney.
- **Secondary, H3.** Compare `drop` between charged and neutral native ligands. Mann-Whitney.
- **Reported either way.** Every pair appears in the results table, including pairs where the apo structure ranks the native ligand *better* than the holo one. Those are the interesting failures and they are not dropped.

Secondary tests are not corrected for multiplicity and are described as exploratory.

## Known limits, stated before the run

- One scoring function, Vina. A result here is a result about empirical scoring functions of that family, not about docking in general.
- One conformer per decoy, which is dock-check's default. Fine for decoys and not enough for a compound anyone cares about.
- The decoy pool is approved drugs from ChEMBL. It is a hard and realistic pool and it is not matched to each target's chemistry.
- "Apo" here means no ligand in this site in this crystal. It does not mean the protein was crystallised without ligands present.
- Crystal structures are not conformational ensembles. A side chain position is one observation.

## Deviations from this protocol

**2026-11-30, sampling.** The rule above says candidate accessions are taken in alphabetical order of UniProt accession. They are, but the pool they are taken from is not every strict-apo structure in the PDB. `select_pairs.py` reads a bounded page of apo entities, which the PDB returns in its own order, and sorts the accessions found there. Alphabetical order still decides which of those are used, so it is still a draw rather than a selection, but the pool is a slice of roughly 20,000 entities rather than all of them. Recorded rather than fixed, because fixing it means paging the whole set and the slice is not correlated with the outcome.

**2026-11-30, matching residues.** Rule 2 is applied by matching residues on their number and then measuring identity, with no sequence alignment. Two structures of the same protein numbered differently will fail rule 2 and be dropped, even though they would pass under an alignment. The pilot dropped one pair this way, P00509 at 0.47 identity over 386 matched residues. The cost is pairs lost, not pairs wrongly kept, so the set is smaller than it could be and not contaminated.

**2026-11-30, two bugs found before any docking.** The selector reported every protein with no holo partner as an API failure, because a no-hits search returns HTTP 204 with an empty body. The ligand lookup returned nothing for every entry, because one GraphQL field name was wrong and the error was being read as an empty result. Both were fixed, nothing had been docked, and no selection rule changed.

## Pilot result, 2026-11-30

Three pairs, 200 decoys each, 96 minutes. Recorded here before any rule was changed.

| Protein | apo | holo | Ligand | apo site | `pct_holo` | `pct_apo` | `drop` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| O67135 | 1C3P | 1C3R | TSN | side-chain, 7/22 | 39.4 | 54.0 | -14.6 |
| O85465 | 1A3H | 1H2J | DCB | side-chain, 2/35 | 55.8 | 30.7 | +25.1 |
| O92956 | 1ASV | 1A5V | Y3 | clear, 0/23 | 59.6 | 69.2 | -9.6 |

H1 is not supported by these three, and the pilot cannot be read as evidence against it either, because of what the holo column shows.

**The holo controls failed.** A native ligand in the structure it was crystallised in should beat most of its decoys. These beat 39, 56 and 60 percent of them. Every native scored within 0.4 kcal/mol of the median decoy, in both receptors. The natives are not distinguishable from randomly drawn approved drugs anywhere in this pilot, so the percentile is close to a coin toss and a swing of fifteen points means nothing.

That is a problem with the selection rules, not with the measurement code. Rule 4 asks only that the ligand be drug sized. It does not ask that it bind. A weakly bound 22 atom ligand cannot lose rank it never had, so a pair like this can only contribute noise. The UXS1 case that prompted all of this had a holo control at the 88th percentile, which is what gives a drop something to be measured from.

Two things follow, neither of them applied yet.

1. The measurement noise has not been quantified. Until the same receptor is docked twice under different seeds, there is no way to say whether a 15 point swing is a result or a reroll.
2. Any rule added to exclude dead controls must not be derived from the docking itself. Selecting pairs on a high `pct_holo` and then measuring `pct_holo - pct_apo` would manufacture positive drops out of regression to the mean. An independent criterion, such as measured affinity or how far the ligand is buried, does not have that problem.

