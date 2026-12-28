# The `screen` command

```
bin/run.py screen FOLDER                 inventory, pilot of 20, quality gate, everything, heavy queue, reports
bin/run.py screen FOLDER --pilot-only    stop after the pilot and its gate
bin/run.py screen FOLDER --full          the same as the plain command
bin/run.py screen FOLDER --export ID..   the cleaned CIFs and full record of single structures from a finished run
      --out DIR   --workers N   --heavy-hours H
```

`FOLDER` is one collection of CIFs or a parent of several. The supplied files are only read. Results go to `results/screen/all` when
`FOLDER` is this project, otherwise to `results/screen/<folder name>-<hash>`. Settings are in `config/screen.yaml`, each with its
justification; sources for the material warnings are in `config/risks.yaml`.

The stages of the original pipeline (`bin/run.py all`) are untouched and stay the baseline. The command calls their code for contacts,
packing, water's affinity and charges, so both compute the same quantities the same way.

## What happens, in order

| step | module | needs | result, stored under |
|---|---|---|---|
| inventory | `discover.py` | the folder | every CIF with size, SHA-256, collection, source identifier, evidence of synthesis; `dataset_manifest.csv` |
| molecules and feeds | `feed.py` | PubChem 3D records, `config/operating.yaml` | InChIKey check, conformers, `operating_pH_2.2.yaml`, `operating_pH_7.yaml` |
| cleaning | `clean.py` | a file's bytes | facts and audit trail (`clean`, by file hash), cleaned structure (`structure`, by structure hash) |
| duplicates | `main.Screen.group` | cleaning | which files are the same crystal |
| A to C | `judge.early` | cleaning | elements, overlaps and bonds, formula and charge |
| D, E | `pores.opening` | cleaned structure, Zeo++ | `opening` |
| F | `pores.fit` | D and E passed or in review | `fit` |
| G | `evidence.py`, `config/stability.yaml` | the framework's identity | one call per feed, not stored: it is a table lookup |
| verdict | `judge.verdict` | all of the above | recomputed each time from stored results |
| properties | `props.py` | a passing framework | `geometry`, `contacts`, `room`, `acid`, `pacman`, `water`, `eqeq`, `water_eqeq` |
| order | `order.py` | properties, `config/benchmark.yaml` | rank, tier, score and the robustness figures |
| warnings | `warn.py` | cleaning, properties | text beside the ranking |
| heavy queue | `heavy.py` | the final order | `bind_<molecule>`, `dft_<molecule>` |
| tables, report | `outputs.py`, `report.py` | everything stored | CSVs, `summary.json`, `REPORT.md` |

`gate.py` runs the pilot, its quality gate and the final integrity check; `baseline.py` compares with the original CoRE MOF 2024 screen and
with the hMOF sample; `protect.py` compares the protected files with the hashes in `config/protected.json`.

A structure leaves at its first definitive failure and costs nothing after that. Only checks A to G can reject.

## The same crystal, the same framework

Two files hold the **same structure** when all of these agree: reduced composition; bond graph (Weisfeiler-Lehman hash over elements and
bonds); number of interpenetrating nets; and the average distances to the first 100 neighbours, each within 0.05 A (average minimum
distances, 10.46793/match.87-3.529W). The last one covers lattice and coordinates without depending on the choice of cell or origin. It does not
see handedness: mirror images count as one structure, which is right here because HMF is not chiral. A different linker or functional group changes the composition or
the bond graph, so relatives are not merged. Every source file stays linked to its structure in `structures.csv`.

Several structures can be determinations of the **same framework**: the bond graph agrees once unbound species and terminal ligands are
left out. They are screened one by one. The ranking has **one row per framework**, held by the passing structure with the fewest doubts
about its file; the others are counted beside it and point to it in `structures.csv`. Otherwise a much-studied framework would fill the first pages.

## Records, hashes, resuming

Everything computed goes into one SQLite file, `store.sqlite`. Each result carries a key: a hash of the code that made it, the settings it
used, the tool's binary and the molecules. If any of these changes, only the results that depend on them are computed again. Structures are
named by the hash of their cleaned atoms, so a changed CIF becomes a new structure instead of inheriting old results.

Which stage depends on which:

```
file bytes -> clean -> opening -> fit
                    -> geometry, contacts, room, acid
                    -> pacman -> water, bind_* -> dft_*
                    -> eqeq   -> water_eqeq
```

A run that is stopped loses at most the last few seconds of work. The next run finds added, removed and changed files from the manifest,
keeps what is still valid and goes on. Tables are written to a temporary file and moved into place, so a table is never half written. The pilot is not
repeated if nothing it rests on has changed.

## Locks

`prov.exclusive()` holds one lock file for the whole project. A second screen, or any expensive stage of the original pipeline, is refused
while one is running; it is not queued. Heavy jobs run one at a time inside the same lock.

UMA may take 0.6 of the graphics memory that macOS recommends as the most. Without a cap PyTorch kept freed memory: a cell of 573 atoms
that needs 6.5 GiB took 18 and pushed other programs out to disk. A cell that needs more than the cap is recorded as not possible.

## What an answer can be

| status | meaning |
|---|---|
| PASS | every check passed in at least one of the two feeds; `status_differs_because` says if the other feed differs |
| FAIL | a check found a definite reason; the first one is given |
| REVIEW | the answer rests on a judgement: an opening up to 1 A narrower than HMF, or a formula that does not balance although its collection calls it neutral |
| COULD NOT ASSESS | a tool failed, ran out of time, or the file leaves the atoms' places open; never counted as a failure |

A calculation that fails for one structure is recorded with its reason and the run goes on. The run stops only for the project itself: HMF
cannot be verified, the pilot's gate does not pass, the lock is held, the disk is full.

## Choices that a reader may want to question

- Zeo++ is version 0.3, compiled with optimisation (`bin/build_zeopp.sh`). Its output is the same as that of the slower build the original
  pipeline used, compared character by character on 47 structures with the quick settings and 12 with the full one.
- Pore sizes are first computed with a quick setting that reads up to 0.5 A too wide. It decides only where that margin cannot matter; the rest
  is computed at full accuracy. After the full run 300 of the quick verdicts are repeated.
- Zeo++ stops on crystals without hydrogen atoms. They are given one hydrogen hidden inside a larger atom, which leaves the pores unchanged.
- Calculations use the primitive cell. The cleaned CIF keeps the file's own cell.
- Water's affinity uses the original pipeline's force field. Elements it lacks (lanthanides, alkaline earths, iodine and others) take UFF's published values.
- A framework whose metal-linker class usually survives in water is still `unknown`. A class with published breakdown at the feed's pH fails;
  exceptions exist, so an individual framework may be rejected wrongly.
- Structure files without a named paper stay `unknown` as to whether they were made, even if they carry a CSD refcode.
