# Working scripts

Not part of the pipeline. They were kept outside the project while the work below was going on, and are saved here so that nothing is lost. Each finds the project by its own place in it, except the trials in `filled_pores/`, which keep the paths of the computer they ran on.

| File | What it is for |
| --- | --- |
| `cp2k.sh` | Runs the 26 CP2K energies one at a time, then compares UMA with them |
| `cp2k_progress.log` | Its progress when this was committed |
| `cp2k_checks.py` | Checks each finished energy; `repeat <job>` runs one again to compare time and energy |
| `after_cp2k.py` | Edits that wait for the CP2K comparison to end, because they touch files its records are hashed against |
| `filled_pores/` | Trials and checks of the filled-pore simulation (`src/hmfscreen/gcmc.py`) |
| `dry2.py`, `account.py`, `lint2.py` | Build the report from stand-in values, count every database entry, look for unused names |
| `uma_cut_test.py`, `uma_cut_test.json` | Whether UMA needs the whole cell for a binding energy, or only the atoms near the molecule. It needs the whole cell |
| `hydrogen_test.py`, `.json`, `hydrogen_test_geometries.json` | Whether the short bonds to hydrogen in X-ray structures mislead UMA. They do, by up to 25 kJ/mol; DFT hardly notices |
| `start_test.py`, `.json` | How much a binding estimate depends on where the molecule starts. By up to 29 kJ/mol, because the places tried miss hydrogen bonds |
| `final.sh` | Runs every stage again in a copy of the project and stores the results in `rerun/`, so that the baseline of 28 December stays as it is |
