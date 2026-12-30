# Where the work stands

30 December 2026. Everything asked for so far is finished. Nothing is running.

## Finished

- **Original screen** of the open CoRE MOF 2024 release at both pH values, run once more in full on 30 December 2026 with the data from the papers and all corrections:
  [rerun/REPORT.md](../rerun/REPORT.md). `results/` and `report/` still hold the run of 28 December. They are the baseline of the `screen` command, whose brief forbids overwriting them.
- **The `screen` command** for any folder of CIF files ([SCREEN.md](SCREEN.md)) and its run over all 260,971 supplied files:
  [results/screen/all/REPORT.md](../results/screen/all/REPORT.md), in short in [closing.md](../results/screen/all/closing.md).
  [NOTES.md](NOTES.md) holds what is worth knowing about single frameworks, files and sources.
  [SOURCES.md](SOURCES.md) lists the web pages that were consulted.
- **Binding estimates** from rank 1 to 44, in the six hours that the settings allow. Frameworks with more than 1,000 atoms do not fit into this computer's memory. For five small ones DFT checks the estimates.
  UMA is off by 8.0 kJ/mol there (root mean square, 15 energies), more than the 5.7 it was held to in ZIF-8 and UiO-66.
- **Data from the twelve supplied papers**, checked number by number against their text.
- **UMA against experiment.** It fails its test, so it predicts no uptake. With hydrogens at the lengths that neutron diffraction finds it comes within the limit for NU-1000 but still misses ZIF-8 by far, and both had
  to pass ([NOTES.md](NOTES.md)).
- **UMA against CP2K.** All 26 energies have converged. At six geometries UMA differs from DFT by 5.2 kJ/mol (root mean square; limit 5.7). Its usual recipe, the difference of separate runs,
  misses by 10.9. The pass depends on the planned correction for basis-set overlap: without it the difference would be 11.9.
- **The classical model on the same two isotherms.** By their slope at low concentration it fails on both. With HMF already in the pores (`bin/run.py filled`, `results/filled_pores.json`) it
  passes on ZIF-8 and fails on NU-1000, where it binds HMF 13 times too strongly and a factor of 8 was allowed. Both had to pass, so simulated uptake and selectivity stay `None`.
- **Tests:** all 261 pass, 141 of them for the `screen` command. The 182 protected files of the UMA and CP2K work and of the baseline are unchanged, and so are all 260,971 supplied CIFs.

## What is open

1. **No uptake or selectivity is predicted.** No model passed its test against measured isotherms. The rankings are an order in which to test.
2. **Dried crystal files among the first places.** 31 of the first 100 ranked frameworks stand there as files that lost the water on their metals, because no complete file of them passes with as few doubts.
   They probably stand too high.
3. **A wider search for the places in the binding estimates.** The twenty places tried miss hydrogen bonds, so an energy can be too weak by 20 to 30 kJ/mol, and the estimates do not tell HMF from levulinic acid
   ([NOTES.md](NOTES.md)). Trying more places and relaxing several would take roughly 10 to 15 hours for the first 44 frameworks.
4. **Binding estimates from rank 45 on.** `bin/run.py screen .` goes on where the queue stopped; `--heavy-hours H` sets another budget. All that remain would take about nine weeks on this computer.
5. **The history of this branch holds three files of more than 100 MB** (two versions of `results/screen/all/store.sqlite` and one of `store.sqlite-wal`; 115 to 123 MB). They are no longer part of the current
   state, but GitHub refuses a push that contains files of that size. A clean branch from `main`, made with `git merge --squash screen-all-datasets`, leaves them behind and changes nothing here.
6. **Two runs of the original screen lie side by side**, the baseline and `rerun/`. If the new one should take the old one's place, the check that the baseline files are unchanged has to be told where the old ones
   went, because the `screen` command stops at that check.

## Before changing anything

- Stop a running screen before editing `src/hmfscreen/screen/`, the modules it imports, `config/screen.yaml`, `config/stability.yaml`, `config/risks.yaml`, `config/benchmark.yaml` or `data/cod/compared.json`.
- `bin/run.py all` writes into `results/` and `report/`, over the baseline. `dev/final.sh FOLDER` does the same work in a copy.
- Corrections made along the way are listed in `config/findings.yaml` and printed in the report.
