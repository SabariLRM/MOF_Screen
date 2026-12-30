# Which published MOFs could recover HMF from a biorefinery stream?

This project screens the open part of the CoRE MOF 2024 database (1,472 crystal structures) for frameworks that could take
5-hydroxymethylfurfural (HMF) out of an acidic aqueous stream that also holds levulinic acid, formic acid and glucose. It
compares the result with published HMF measurements.

**The answer is in [rerun/REPORT.md](rerun/REPORT.md).** The tables behind it are the CSV files beside it. The same question, put to all
260,971 crystal files at hand, is answered in [results/screen/all/REPORT.md](results/screen/all/REPORT.md).

No uptake is predicted. Measured frameworks are ordered by their published uptake. Untested ones are sorted into tiers by what
their structure allows, which says what to measure first and nothing more.

## Folders

| Folder | What it holds |
| --- | --- |
| `rerun/` | The last complete run, with every correction: its report, tables and records ([rerun/README.md](rerun/README.md)) |
| `report/` | The report and tables of 28 December. With `results/*.json` they are the baseline that the `screen` command is compared with, so they stay as they were |
| `config/` | Everything entered by hand: the feed, the thresholds with their justification, the values copied from papers with DOI and conditions, stability evidence, corrections, and what would falsify each stage |
| `results/` | One record per stage: command, tool version, hashes of its inputs, output, and what would falsify it. `results/raw/` keeps the tools' own output |
| `src/hmfscreen/` | The code, one module per stage; `screen/` holds the `screen` command |
| `data/` | The database, abstracts, crystal structures and parameter files as downloaded |
| `dft/`, `competition/` | Inputs for CP2K and RASPA2 that are ready to run |
| `opt/`, `env/` | External programs, and the exact package versions of the four Python environments |

## Run it

```
.venv/bin/python bin/run.py all              # runs each stage whose inputs have changed. Here it would overwrite the baseline
dev/final.sh FOLDER                          # runs every stage again in a copy of the project and stores the results in rerun/
.venv/bin/python bin/run.py report           # one stage on its own
.venv/bin/python bin/run.py reparse          # reads the kept tool outputs again and compares; runs no tool
.venv/bin/python -m pytest tests             # the tests
```

To screen any folder of CIF files, large or small:

```
.venv/bin/python bin/run.py screen FOLDER                # inventory, a pilot of 20 structures and its quality gate, then everything
.venv/bin/python bin/run.py screen FOLDER --pilot-only   # stop after the pilot
```

It reads the supplied files and never changes them, sends every structure through the same seven checks, ranks those that
pass as an order in which to test them, and then spends a set number of hours on binding estimates from rank 1 downward. A
stopped run goes on where it was. Results for this folder are in `results/screen/all/`, starting with `REPORT.md`.
[docs/SCREEN.md](docs/SCREEN.md) explains how it works, and [docs/NOTES.md](docs/NOTES.md) says what to know about single frameworks, files and sources before testing one. [docs/SOURCES.md](docs/SOURCES.md) lists the web pages that were consulted.

A stage refuses to use a record whose inputs have changed since it was written, and names the stage to run again. Only one
expensive stage runs at a time: a second one is refused, not queued.

| Stage | What it does | Tool |
| --- | --- | --- |
| `target` | HMF's structure, shapes and size, and the feed's pH | RDKit, xtb 6.8.0 |
| `identity` | Finds the entries that are copies of one framework | own code |
| `ingest` | Formula, charge and distances of every entry | pymatgen |
| `geometry`, `geometry reexecute` | Can HMF enter the pores? The second computes a sample of pore sizes again | Zeo++ 0.3 |
| `mofcheck` | Impossible bonds and overlapping atoms | MOFChecker 0.9.6 |
| `stability` | Published evidence for each framework at both pH values | literature |
| `channels`, `channels sensitivity` | Contacts HMF can make in each framework, with and without small overlaps between atoms | own code |
| `packing` | How much HMF fits | own code |
| `henry`, `charges` | How strongly the dry framework attracts water, with two charge methods and two kinds of hydrogen on O-H and N-H groups | own insertion code, checked against RASPA2; PACMAN 1.4.2, EQeq |
| `zifs` | Does that measure reproduce a published ZIF series? | as above |
| `guests`, `torsions`, `hydration` | Models of HMF and the acids, how freely HMF turns, and their energy in water | PySCF, xtb 6.8.0 |
| `node` | Puts the stripped oxygens back on NU-1000 | xtb |
| `validate`, `validate zif8` | The classical model against two measured isotherms | own sampler, checked against RASPA2 2.0.47 |
| `filled` | The classical model on both isotherms again, with the pores as full as in the experiments | own Monte Carlo code, checked against RASPA2 |
| `ml isotherms`, `ml dft` | The machine-learned model UMA on the same isotherms, and against DFT | fairchem-core 2.27.0 |
| `literature` | Selectivities and uptakes worked out from the papers | own code |
| `compete` | Mixture inputs, and the effect of pH | RASPA2 |
| `dft` | Inputs for binding energies. `dft parse` reads the runs back | CP2K |
| `benchmark` | Does the screen keep the frameworks known to work? | own code |
| `report` | The report and its tables | own code |

Five stages are run by hand and are not part of `all`:

- `abstracts` downloads the abstracts of the database's papers from PubMed and OpenAlex. Those services change, so the copy in
  `data/abstracts/` is the one the stability calls rest on.
- `digitise FOLDER` and `sources FOLDER` read the supplied papers. The first takes data points from their plots, the second
  checks every copied number against the paper's text.
- `ml geometries` and then `ml cp2k` compute the DFT energies UMA is compared with. The second takes about two hours and resumes
  where it stopped.

## What is not included

- **The papers.** `config/sources.yaml` lists the twelve files by name, DOI and hash.
- **UMA's licence.** The weights in `opt/uma/` belong to Meta and came under their own licence, which could not be read here. Do not
  pass them on before checking it. `config/uma.yaml` holds their origin and hash.
- **Structures that need a CSD licence.** They are missing from the open part of the database, and so from the original screen. The `screen`
  command read collections that were made from the CSD. Those files are not in the repository; the tables name them.
- **On GitHub also:** the abstracts in `data/abstracts/` (`bin/run.py abstracts` fetches them), one page of the NIST WebBook that
  `config/operating.yaml` cites, and atom positions from files that come from the CSD or from a collection without a stated origin: eight
  files among the pilot's structures and `dev/hydrogen_test_geometries.json`. The compiled parts of RASPA2 run only in the folder they were
  built for, so they are missing too (what to install is below), and so are two raw outputs of the re-run that name a temporary folder.

## Whose data and programs

The licence on GitHub covers this project's own code and texts. `data/coremof2024/` is the public part of the CoRE MOF 2024 dataset, unchanged:
Zhao, Brabson, Chheda, Huang and others, [10.5281/zenodo.15055758](https://doi.org/10.5281/zenodo.15055758), under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The other data in `data/` and the programs in `opt/` keep the terms of their makers.

## Setting it up elsewhere

It was built on an Apple M4 with macOS 26. The four environments use Python 3.12 and the versions in `env/`: `main` in `.venv`, the
others in `opt/venv-mofchecker`, `opt/venv-pacman` and `opt/venv-uma`. `opt/` also needs RASPA2 2.0.47, Zeo++ 0.3 and xtb 6.8.0.
The `screen` command uses a faster build of the same Zeo++ source, made by `bin/build_zeopp.sh`.
CP2K 2026.1 comes from Homebrew. PySCF's package for macOS lacks one term of its water model; `opt/pyscf-smd/build.sh` adds it. The C
code compiles itself on first use. UMA is set to use an Apple GPU; on another machine, change `device` in `src/hmfscreen/ml.py`.
