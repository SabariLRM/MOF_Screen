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
| cleaning | `clean.py`, `ions.py` | a file's bytes | facts and audit trail (`clean`, by file hash), cleaned structure (`structure`, by structure hash) |
| duplicates | `main.Screen.group` | cleaning | which files are the same crystal |
| shared papers | `lattice.py` | cleaning | the paper of another file that shows the same crystal, for structures without one |
| sound framework | `skeleton.py` | check B found something that cannot be | whether the framework is sound without its hydrogens and loose ions: `skeleton` |
| charge balance | `balance.py` | cleaning | the formula's balance, counted again with corrected linker charges: `balance` |
| bound solvent | `ends.py` | the charge of some molecule could not be told | solvent and gas molecules on metals that the cleaning did not know, the balance and the framework's identity with them known: `ends` |
| missing ions | `loose.py` | the formula needs hydrogens that the file does not show, or a metal charge outside the usual ones | whether the atoms have room for them: `loose` |
| A to C | `judge.early` | cleaning | elements, overlaps and bonds, formula and charge |
| D, E | `pores.opening` | cleaned structure, Zeo++ | `opening` |
| which framework | `nets.py` | D passed or in review, another crystal of it did, or it has evidence of its own | `net` |
| F | `pores.fit` | D and E passed or in review, or the framework is known to open | `fit` |
| metals that hold it | `grip.py` | a weakly bound metal that may be a loose ion or complex, D and E passed or in review | the bonds of the metals that the framework needs: `grip` |
| kind of nitrogen ring | `stability.azoles` | zinc, copper, nickel and similar metals on five-membered nitrogen rings, D and E passed or in review | `rings` |
| B again | `hold.py` | chains, layers and cages that got through D to F | `hold`: whether they touch each other |
| G | `evidence.py`, `config/stability.yaml` | the framework's identity | one call per feed, not stored: it is a table lookup |
| verdict | `judge.verdict` | all of the above | recomputed each time from stored results |
| bare metals | `balance.places` | a passing structure | metals with room for one more ligand, for the warnings: `bare` |
| properties | `props.py`, `settle.py`, `eqeq.py` | a passing framework | `geometry`, `contacts`, `room`, `acid`, `pacman`, `water`, `water_sites`, `eqeq`, `water_eqeq`, `water_eqeq_sites`, `without_metal`, `on_metals` |
| order | `order.py` | properties, `config/benchmark.yaml` | rank, tier, score and the robustness figures |
| abstracts | `papers.py` | DOIs of the passing frameworks | `data/abstracts/`; what they mention about water and acid, for a reader to follow up. No verdict uses it |
| warnings | `warn.py` | cleaning, properties | text beside the ranking |
| heavy queue | `heavy.py` | the final order | `bind_<molecule>`, `dft_<molecule>` |
| tables, report | `outputs.py`, `report.py` | everything stored | CSVs, `summary.json`, `REPORT.md`, `closing.md` (the short account printed at the end) |

`bin/cod_check.py` compares the files of the frameworks that rank high with the Crystallography Open Database and keeps the answers in `data/cod/compared.json`, which checks and warnings read.

`gate.py` runs the pilot, its quality gate and the final integrity check; `baseline.py` compares with the original CoRE MOF 2024 screen and
with the hMOF sample; `protect.py` compares the protected files with the hashes in `config/protected.json`.

A structure leaves at its first definitive failure and costs nothing after that. Only checks A to G can reject.

## The same crystal, the same framework

Two files hold the **same structure** when all of these agree: reduced composition; bond graph (Weisfeiler-Lehman hash over elements and
bonds); number of interpenetrating nets; and the average distances to the first 100 neighbours, each within 0.05 A (average minimum
distances, 10.46793/match.87-3.529W). The last one covers lattice and coordinates without depending on the choice of cell or origin. It does not
see handedness: mirror images count as one structure, which is right here because HMF is not chiral. A different linker or functional group changes the composition or
the bond graph, so relatives are not merged. Every source file stays linked to its structure in `structures.csv`.

One of the files stands for the structure, and the others take its verdict. Two determinations of one crystal can differ by a tenth of an angstrom in their
opening, so close to a limit a duplicate would sometimes have been judged otherwise. The final check measures 300 of them on their own and `integrity.md` says how many.

Several structures can be determinations of the **same framework**: the bond graph agrees once unbound species, terminal ligands and hydrogens are
left out, and the metals and linkers close into the same net. For a three-dimensional framework the number of interpenetrating nets must agree, too. How many layers or chains a cell holds does not count. The bond graph alone is not enough. Polymorphs such as NU-1000 and NU-901 have the same
surroundings around every atom, and the first pass over the supplied files took them for one framework. `nets.py` counts the metals and linkers that lie 1, 2, 3 ... 20
bonds away from each metal, with their kinds and the number of shortest paths to them. In the CoRE entries of the original pipeline it separates all 41 pairs that share a bond
graph but not a topology name, and none of the 653 pairs that share both. Two nets that agree in all 20 shells would still be taken for one, and so would layered
frameworks that differ only in how the layers are stacked.

A solvent molecule on a metal is a terminal ligand and does not belong to the framework. The cleaning recognises such molecules by their charge, and the original pipeline's rule cannot give one
where an oxygen touches a metal and only one other atom, because an alkoxide looks like that as well as a ketone. Dimethylformamide is such a molecule, and so are dimethylacetamide, dimethyl sulfoxide and
acetone. A crystal with dimethylformamide on its metals therefore counted as another framework than the same crystal without it. `ends.py` names these molecules, and carbon monoxide, nitrogen and other gases, by
their formulas (7,692 structures), balances the charge again and identifies the framework without them.

Two files of one crystal can still differ in a ligand that a collection took off the metal, such as picoline, in what was made of disorder, or in hydrogens. They count as one framework too, and the fullest version stands
for it (`evidence.versions`). There is one exception. If the bare version is also the only version of some other crystal, in a file from which nothing bound was taken, it is a framework in its own right. An example is the
parent of a series that differs in the amine on its metals. Together the two rules merge about 1,050 frameworks into others.

A file that lacks hydrogens would look like a framework of its own. Entries of one CSD refcode family are determinations of one compound, so they count
as one framework if they share the net, the number of nets, and all elements per metal atom apart from hydrogen and oxygen (`evidence.one_crystal`).

- A file from a paper's supplement and the CSD entry made from it carry different names, but their lattices agree number for number, within 1 part in 100,000 (`evidence.twins`). They are treated like one family. The net
  may even differ here, because the article's file can hold both places of a disordered oxygen. Computer models with another metal keep the lattice of their parent and are left out.
- CIGXIA, a crystal of MIL-100(Fe), has no hydrogens and draws its benzene rings with bonds of 1.45 A. The cleaning takes these for single bonds and adds two hydrogens to a carbon where one belongs. The same
  happened in 29 other structures. With one hydrogen each no verdict changes: those that check B rejects or sends to review have faults that do not come from these hydrogens, and the openings that were measured again stay on the
  same side of the limit. The rule was therefore left as it is, and `same_framework` in `config/screen.yaml` joins the two crystals of MIL-100(Fe).
- One badly drawn file must not join two frameworks. SABVUN01 gives the benzene rings of MIL-53(Al) the hydrogens of the cyclohexane rings of CAU-13(Al), and for a while the two counted as one. Two versions therefore stay
  apart if other crystals show each of them alone, in a sound and complete file, and only one family shows both.
- About 290 ranked crystals have no bond graph, because only long bonds hold them together. They are one framework if the name of the compound and the elements apart from hydrogen agree (`evidence.unnamed`).

The structures of one framework are screened one by one. The ranking has **one row per framework**, held by the passing structure with the fewest doubts
about its file; the others are counted beside it and point to it in `structures.csv`. An organic solvent on the metals counts as two doubts, because water takes its place in use and the file shows
neither the pores nor the walls that HMF would meet. Several collections take the bound water off the metals. Such a file counts as doubtful if another file of the compound has more ligands on its metals, and
if two files are equally good, the one with more water on its metals stands for the framework. Where only a dried file can stand, the ranking says so (`stripped_water`). How much that matters is measured on the frameworks that pass in both forms: `Screen.without_water`
puts the dried file in the place of the complete one and orders everything again. The places are in `validation/water_on_the_metals.csv`, and the report sums them up. If one crystal of a framework fails and another passes, for example a closed and an
open form, `failed.csv` names the one that passes. Otherwise a much-studied framework would fill the first pages.

## Evidence about a framework

Published stability, flexibility and HMF uptake are listed by framework name in `config/stability.yaml`, `config/flexible.yaml`, `config/benchmark.yaml` and `config/screen.yaml`. Each name has a
reference crystal, and every structure that is the same framework gets its evidence. `references` in `config/screen.yaml` says for the supplied files how each reference was identified, and
`no_reference` why some measured frameworks have none. `stability_findings.csv` lists every published finding that was used with its DOI, material, level (this framework, its series, its class),
pH, temperature and exposure time as far as they were given. In `ranking.csv` the columns `stability_tested_on_...` say whether the framework itself or a sibling of its series was tested.

A name in the tables comes from this list, or from the paper behind the file if its title or abstract leaves no doubt which framework the file shows (`names_in_papers` in `config/screen.yaml`). Names of the second kind
are for the reader only. No evidence is looked up by them.

Evidence of flexibility has two levels. A framework listed under `flexible` has been shown to take up a molecule at least as large as HMF, by its narrowest width (4.14 A) and by the
smallest circle that its projection fits into (6.65 A); a rigid crystal that is too narrow then does not reject it, and it passes with the mark `flexibility_override`. One listed under
`flexible_for_smaller_guests` has been shown to open or breathe, but only for smaller guests. The rigid crystal alone does not reject it either, and nothing shows that HMF gets in, so it goes to
review. This middle way is a judgement call; the brief knows only the first level. The second list was made by reading the abstracts of the papers behind the structures that fail
checks D to F. A paper that mentions its flexibility only in the full text is missing from it, and so is one without an abstract in OpenAlex or PubMed.

## Records, hashes, resuming

A structure's id (`mof_id`) is S and the first 15 hex digits of the SHA-256 of the cleaned CIF that was calculated, so it also shows that this file has not changed. `original_sha256` is the hash of the supplied file.

Everything computed goes into one SQLite file, `store.sqlite`. Each result carries a key: a hash of the code that made it, the settings it
used, the tool's binary and the molecules. If any of these changes, only the results that depend on them are computed again. A changed CIF
gets a new id, so it cannot inherit old results.

Which stage depends on which:

```
file bytes -> clean -> skeleton, balance, ends
                    -> opening -> fit
                    -> hold
                    -> net
                    -> grip -> rings
                    -> geometry, contacts, room, acid
                    -> pacman -> water -> water_sites
                              -> bind_* -> dft_*
                    -> eqeq   -> water_eqeq -> water_eqeq_sites
```

A run that is stopped loses at most the last few seconds of work. The next run finds added, removed and changed files from the manifest,
keeps what is still valid and goes on. Tables are written to a temporary file and moved into place, so a table is never half written. The pilot is not
repeated if nothing it rests on has changed.

## Locks

`prov.exclusive()` holds one lock file for the whole project. A second screen, or any expensive stage of the original pipeline, is refused
while one is running; it is not queued. Heavy jobs run one at a time inside the same lock.

UMA may take 0.6 of the graphics memory that macOS recommends as the most. Without a cap PyTorch kept freed memory: a cell of 573 atoms
that needs 6.5 GiB took 18 and pushed other programs out to disk. A cell that needs more than the cap is recorded as not possible.
Keeping only the atoms near the molecule is no way round this: in a test the energies came out 5 to 35 kJ/mol too strong (`dev/uma_cut_test.py`).

CP2K needs about 0.64 GiB for every million points of its density grid, which covers the pores as well. Every edge of the cell gets as many points as its own length needs, so slanted cells cost more than their volume suggests.
`heavy.memory` estimates the need from the grid and the atoms. A cell that would take more than 14.4 GiB, or that holds more than 320 atoms with the molecule, is recorded as not possible, unless its runs are already there.
Open frameworks with few atoms, such as the zirconium framework ERARUM, fail by the first limit.

## What an answer can be

| status | meaning |
|---|---|
| PASS | every check passed in at least one of the two feeds; `status_differs_because` says if the other feed differs |
| FAIL | a check found a definite reason; the first one is given |
| REVIEW | the answer rests on a judgement: an opening up to 1 A narrower than HMF, a sound framework whose hydrogens or loose ions are drawn in impossible places, a framework that is published as one that opens but only for smaller guests, a formula that does not balance although its collection calls it neutral, chains, layers or cages that do not touch each other in the file, or a file from which ions or another part of the crystal are missing |
| COULD NOT ASSESS | a tool failed, ran out of time, or the file leaves the atoms' places open; never counted as a failure |

A calculation that fails for one structure is recorded with its reason and the run goes on. The run stops only for the project itself: HMF
cannot be verified, the pilot's gate does not pass, the lock is held, the disk is full.

## Judgement calls in one list

The brief wants every limit justified by physics or a published value, or marked as a judgement call. These are the ones that are choices. Another choice would move structures.

The first table holds the calls that send something to review. The numbers are from the run of 30 December 2026. Each of the 24,699 structures in review is counted once, under its first reason.

| call | in review | where |
|---|---|---|
| An opening up to 1.0 A narrower than HMF goes to review instead of failing | 10,251 | `pore_review_margin` |
| A file without the ions that its framework needs goes to review. Six signs count, and any one is enough | 6,097 | `Screen.without_ions` |
| Chains, layers and cages must touch each other, with 1.04 A to spare | 5,340 | `parts_touch` |
| Hydrogens or loose ions in impossible places are a doubt about the file, not a failure of the framework | 2,105 | `skeleton.py` |
| A formula that does not balance goes to review if a collection calls the file neutral, or if hydrogens or ions are drawn wrongly in it. Otherwise it fails | 577 | `judge.early` |
| A framework that is published as one that opens, but was shown only for smaller guests, goes to review | 205 | `flexible_for_smaller_guests` |
| A file with less than 95 % of the metal atoms of another file of the same crystal holds only a part of it | 70 | `same_content` |
| A bond is impossible below 0.9 of the shortest usual length. For S-O and Cl-O in groups that can turn this is only a doubt | 54 | `shortest_bond` |

The calls in the second table let something through, or decide which file or rule counts. Where one of them casts doubt on a ranked framework, its row carries a warning.

| call | where |
|---|---|
| An oxygen can hold fewer hydrogens the more metals it has. One at the length of a double bond holds none: closer than 1.8 A to vanadium or chromium, closer than 2.0 A to niobium, tantalum, molybdenum, tungsten, rhenium, uranium, neptunium or plutonium | `loose.py` |
| Which charges a metal usually carries. Rare ones are accepted with a warning, and very low ones only for rhenium, ruthenium, osmium, rhodium and iridium | `loose.highest`, `balance.LOW` |
| A surplus of positive charge on aluminium, iron, zirconium and similar metals is excused up to one charge for each hydrogen on an oxygen of the node and for each bare place | `balance.py` |
| A metal is bare if one more ligand would keep 0.9 of the distance that its neighbours keep | `balance.places` |
| Two files show one structure if their average distances differ by no more than 0.05 A | `same_structure` |
| Files of one crystal that differ only in a ligand taken off the metal, in disorder or in hydrogens are one framework, and the fullest version stands for it | `evidence.versions` |
| The file that stands for a framework passes at both pH values if one does. Among those it is the one with the fewest doubts, then the one with the most water on its metals. Organic solvent on the metals counts as two doubts | `Screen.best` |
| A class that usually survives in water is no evidence for one framework. A class that usually breaks down there is a reason to fail it | `evidence.stable` |
| A claim of stability in acid that names no pH counts if the framework's class survives acid as well. If the class breaks down there, the evidence is called contested | `config/stability.yaml` |
| All files of a framework decide its class together. Alkali ions and loose complexes that the framework does not need are left out. A node that holds iron or chromium in two states belongs to no class | `evidence.common_class`, `grip.py` |
| Up to a million random placements of each shape of HMF; if none fits, the structure fails | `placement` |
| Zeo++'s quick setting decides where it stays 0.6 A away from every limit | `zeo_shortcuts` |
| A step that takes too long on one structure is stopped, and the structure is not assessed. The pilot may lose 10 % of its structures in this way | `time_limit`, `gate.FAILURES` |
| "Near the top whatever is chosen" asks for nine of ten random weightings at the first ten places, and for all of them further down | `order.py` |
| A metal is scarce below 1 mg per kg of the Earth's crust | `config/risks.yaml` |
| UMA is tried for cells of up to 1,000 atoms, DFT for up to 320 atoms and 14.4 GiB | `heavy` in `config/screen.yaml` |
| A relaxed molecule counts as bound to an atom below 1.25 times the sum of their covalent radii, and a hydrogen as shared below 1.5 A | `heavy.py` |

The reasons for most of them follow.

## Choices that a reader may want to question

- Zeo++ is version 0.3, compiled with optimisation (`bin/build_zeopp.sh`). Its output is the same as that of the slower build the original
  pipeline used, compared character by character on 47 structures with the quick settings and 12 with the full one.
- Pore sizes are first computed with a quick setting that reads up to 0.5 A too wide. It decides only where that margin cannot matter; the rest
  is computed at full accuracy. After the full run 300 of the quick verdicts are repeated.
- Zeo++ stops on crystals without hydrogen atoms. They are given one hydrogen hidden inside a larger atom, which leaves the pores unchanged.
- Calculations use the primitive cell. The cleaned CIF keeps the file's own cell.
- Hydrogens stay where the file has them, except in the binding estimates. X-rays see a hydrogen's electrons, which lean towards its neighbour, so most files have it about 0.14 A too close:
  among the first 300 ranked frameworks the mean bond length to hydrogen is 0.95 A at the median, and neutron diffraction finds 1.089 A for carbon (10.1107/S0108768110012048).
  1. Pore sizes and placements therefore read slightly wide. They keep the file's places, as the published pore sizes and the original screen do. The final check measures 300 ranked frameworks that pass by less
     than 0.3 A again with the neutron lengths, and the report says how many would be narrower than HMF.
  2. Binding estimates move the hydrogens to the neutron lengths first (`heavy.normal`), because UMA reacts strongly to short ones. In ZIF-8 the correction took HMF from -89.4 to -66.1 kJ/mol with UMA
     and from -72.1 to -70.9 with DFT at the same places (`dev/hydrogen_test.py`).
  3. UMA's test against the two measured isotherms was repeated with the neutron lengths. It now comes within the limit for NU-1000 and still misses ZIF-8 by far. It has to meet both, so it still fails, and no
     uptake is predicted.
- A binding estimate relaxes only the best of twenty places that the classical model proposes. That misses hydrogen bonds: started from the other molecule's hydrogen bond, levulinic acid gained 20 kJ/mol in 437-MOF
  and HMF 29 in ERARUM (`dev/start_test.py`). So the estimates can be too weak by as much, and they do not tell HMF from levulinic acid. A wider search would need several times the computing time.
- PACMAN's package counts neighbours in a loop that grows with the square of the number of atoms. `bin/pacman_run.py` replaces that loop and one of ASE's by
  direct searches. The charges of 166 frameworks came out identical to the last digit.
- Water's affinity comes from a faster program (`insert.c`) than in the original pipeline, with the same sums and the same random numbers. On 8 frameworks with PACMAN's
  charges the Henry coefficients of the two agree to 0.01%, and on 40 with deliberately wild charges to 0.3%.
- Where a few strong sites hold water, uniform insertion never settles: after 1.6 million placements 21% of the passing frameworks still had an error above 30%, and by the original pipeline's
  rule they counted as the least water-repellent. The screen adds a third step (`settle.py`): the same average with half of the placements drawn around the strong sites, each with its known
  odds, as the original pipeline does for HMF. It settled all 84 such frameworks that were tried. On 84 others that uniform insertion had settled, 75 agree within 0.2 in log10 (median difference 0.03).
  In the other nine uniform insertion rested on fewer than 40 effective placements and read up to 0.8 too low, more than its error bar says. `water_henry_found_by` says which way was used.
- The second set of charges, EQeq (10.1021/jz3008485), comes from `eqeq.py` and not from the package pyeqeq 0.0.10 that the original pipeline runs. The equations and the table of ionisation energies are the same, and with the
  package's sums the two agree to the last printed digit. But the package's sums, 5 x 5 x 5 cells with a splitting of 50 A, are not converged: moving the origin of the cell changed the charges of 70 frameworks by 0.035 e at the
  median and by up to 11 e for one atom. `eqeq.py` converges them, and is also about fifty times as fast. It gives no charges for uranium and thorium, which are not in the table, nor where the equations
  have no minimum or put more charge on an atom than it can carry. The package returns numbers in all these cases, 172 e on one carbon atom in the worst one seen.
- Water's affinity uses the original pipeline's force field. Elements it lacks (lanthanides, alkaline earths, iodine and others) take UFF's published values.
- A framework whose metal-linker class usually survives in water is still `unknown`. A class with published breakdown at the feed's pH fails;
  exceptions exist, so an individual framework may be rejected wrongly.
- The class is read from the bonds between metals and linkers. Three things kept a file from showing it, and are now dealt with:
  1. A hydrogen drawn on a carboxylate hides it. One file of Co-MOF-74 (`satnor04_P1_H.cif`) escaped the rule for acid in this way while the 23 others failed by it. So all files of a framework decide together
     (`evidence.common_class`). Files whose formula balances, with nothing missing or impossible in them, decide if there are any. The larger number wins, and at a tie the weaker bond counts.
  2. An alkali ion or a complex in the pores can touch a carboxylate, or hide the class of the rest. `grip.py` leaves out the metals of loose parts, and alkali metals if the framework reaches in as many directions without them.
     Where only potassium or sodium holds the parts together, it stays in.
  3. Iron or chromium can be partly +2 and partly +3, as in many Fe3O nodes. The published evidence is about carboxylates of divalent metals or of trivalent ones, so such a framework stays `unknown`.
- In acid the rule for azolates applies only to frameworks that hold them: five-membered rings whose nitrogens carry nothing but metals. Imidazole, triazole and pyrazole rings with
  hydrogen or carbon on a nitrogen are neutral donors like pyridine. No study of those in acid was found, so they stay `unknown`. Nickel pyrazolates stay `unknown` as well, because one of
  them survives two weeks in boiling water from pH 2 to 14 (10.1039/c1sc00136a, abstract).
- A loose molecule is taken out only if it is neutral. The valence rules in `clean.py` misread some ions, such as guanidinium, and ions drawn in two overlapping positions. So a file is
  cleaned a second time (`ions.py`) if a molecule that was taken out has an odd number of electrons, more hydrogens than its atoms can hold, no neutral form, or a sulfonate group. An ion
  then stays, even if copper or silver could balance the formula without it by taking another charge. An unclear molecule stays unless the rest of the formula balances without it. That
  concerned 917 of the 252,665 distinct files, and 700 of them now hold something in their pores. If what was kept overlaps with itself, the file leaves the atoms' places open and cannot
  be assessed. The opposite mistake was carbon dioxide in the pores, which the first cleaning counted as a carboxylate and kept as an anion. If its three atoms lie on a line it is taken out like any other gas.
- Check B judges what a file shows, and refinement programs place most hydrogens by calculation. Where it finds something that cannot be, its rules are applied again to the framework alone, without
  hydrogens and loose ions (`skeleton.py`). If the framework is sound, the file goes to review and its formula is not trusted; the other checks go on, and any of them can still reject it. That is a judgement
  call. Of 11,908 structures that failed check B, 2,253 are now in review, 31 pass everything, and 4,193 fail a later check instead.
- A bond is impossible below 0.9 of the sum of the triple-bond radii of its atoms (10.1002/chem.200401299). For S-O and Cl-O that sum is longer than the usual bond, so 0.9 of the usual length counts there: 1.45
  and 1.42 A, the medians of 20,600 and 12,100 such bonds in the supplied files.
- The charge of a linker follows from its atoms and bonds. The original pipeline's rule (`framework.py`, left as it is) gets a few kinds wrong, which showed when it was held against the 143,000
  files that a collection calls neutral. `balance.py` corrects them: a porphyrin or phthalocyanine on a metal is -2, not -4, a dipyrrin -1, a corrole -3, and pyridine N-oxides and rings that
  share a nitrogen are neutral. Cyanocarbons such as TCNQ, cyclopentadienyl and everything that would be left with an odd number of electrons count as unknown, and an unknown charge is no
  failure. Oxidation states below those of the metal's inorganic compounds are accepted only for rhenium, ruthenium, osmium, rhodium and iridium. That is a judgement call; without it zinc(I) or
  copper(IV) would excuse a file that lacks ions. X-rays hardly show whether an oxygen on aluminium, iron or zirconium is water, hydroxide or oxide. A surplus of positive charge on such metals is
  therefore let through, with a warning, up to one charge for each hydrogen on such an oxygen and for each bare place.
- A metal counts as bare if one more ligand would find room on it: at least 0.9 of the distance that its neighbours keep among themselves, and no other atom nearer than the metal
  (`balance.places`). The original rule asked for the full distance at tabulated bond lengths and missed most five-coordinate aluminium, chromium and iron. The warnings about bare metals and
  missing coordinated water rest on this.
- A dried crystal can be open where the wet one is not. MOF-14 opens 5.4 A with bare copper and 2.8 A with water on it. If no crystal of a framework that has water on its metals lets HMF in, the file with bare
  metals still passes, and the ranking carries the warning `closed_by_water` with the opening of the wet crystal. It is no reason to reject: HMF might take the place of the water. The same is said of larger ligands,
  such as pyridine or dimethylformamide, under `closed_as_made` (`Screen.shut`): there it is open whether the framework survives their loss at all.
- Some collections take the ions out of charged frameworks. Such files look more open than the crystal is: by 2.5 A at the median, and in most cases the file that kept its ions fails. They go to
  review (`Screen.without_ions`). Any of six signs is enough:
  1. The formula lacks more positive charge than its oxygens and nitrogens could hold as hydrogens (`loose.py`). An oxygen forms at most four bonds. One in the middle of four metals, as in MOF-5, takes no hydrogen, one
     on three metals takes one, and one at the length of a double bond from uranium, vanadium or molybdenum takes none. Every place that could take a hydrogen is counted, so that a doubt speaks for the file. The nets of
     six europium or erbium atoms per cluster fail this count by two cations per cluster.
  2. The collection says that the file carries a net charge, or another file of the same crystal and framework holds ions that this one lacks. That hydrogens may be missing from a file does not weaken the word
     "charged": of 47 such files of LitMOF-DB whose crystal the CSD MOF Collection names as well, that collection calls 36 charged, against 69 % of all files that LitMOF-DB calls charged.
  3. The abstract of its own paper names the ions (`ions_in_papers` in `config/screen.yaml`). The abstracts of 373 ranked frameworks that speak of ions or charged frameworks were read for this.
  4. The CSD MOF Collection keeps the ions and writes `_charged` into the name of every charged framework. Such a file goes to review if no ion is found in it, and so does every other file of that crystal and framework
     without ions, even if another collection calls it neutral. The exception is a framework that the CSD MOF Collection calls uncharged in another crystal, as it does with HKUST-1.
  5. The CSD MOF Collection does not hold this crystal, but it calls the same framework charged in others and uncharged in none, and the formula of the file is not neutral with one usual charge for each metal. This is so
     with the chromium and cobalt compounds of the M-BTT series, whose pores hold loose metal ions.
  6. More crystals of the same framework are called charged or hold ions than are called neutral, unless the formula of the file is neutral with one usual charge for each metal.

  A computer model that was made from such a file by replacing a metal goes to review with it.
- A formula can balance only because a metal takes a charge that it hardly ever has, such as nickel(III), copper(III), indium(I) or zirconium(II). The row then carries a warning that says what is probably missing from the
  file: hydrogens or hydroxide where the atoms have places for them, loose ions where they have none. What cobalt, manganese, chromium, palladium and platinum usually carry depends on their neighbours
  (`loose.highest`). Vanadium, chromium, europium, ytterbium and samarium below +3 may also be real: such a metal gives its electron to air. The standard potentials are in `config/risks.yaml` (10.1063/1.555839).
  Which charges count as usual is a judgement call.
- A formula can also be neutral only if atoms of one metal carry different charges, such as iron(II) beside iron(III). Such frameworks exist, but a file without some hydrogens or a loose ion looks the same. The row says so.
  The note changes neither a verdict nor the order.
- A twin with another metal was tried as a seventh sign and given up. It would have been right for the TCNQ frameworks of manganese, whose cadmium and zinc twins hold their cations, but wrong for neutral lanthanide chloranilates, because
  their iron twin mixes iron(II) with iron(III). The manganese files are in review on their paper's word (10.1039/c1ce06104f).
- Some files hold only part of their crystal in another way: one of three interpenetrating nets, chains without the rings threaded on them, a framework without its clusters. A file goes to review if
  another sound file of the same crystal, or its entry in the Crystallography Open Database, holds more metal atoms in the same volume (`Screen.incomplete`). The database was asked only for frameworks
  that rank high. `whole_crystal_confirmed_by` in `ranking.csv` names the second source where there is one, and a warning says where there is none.
- Chains, layers and cages must touch each other in all three directions, with 1.04 A to spare for hydrogens that a file may lack. Otherwise nothing in the file holds them where they are, and
  the space between them is not shown to be a pore. Such files go to review. That takes about 1,950 of the 7,101 chain, layer and cage frameworks that would otherwise pass. In 400 random ones the count hardly
  depends on the limit between 0.6 and 1.0 A. Some layered frameworks do swell to let guests in; that counts as published flexibility, not as something a file can show.
- Zinc carboxylates with MOF-5's cluster, Zn4O(RCO2)6, are such a class at both pH values: in a comparison in water every zinc framework tested decomposed on extended exposure
  (10.1021/la103234u, abstract). The cluster is recognised by its atoms and bonds, also where the charge of a linker cannot be told (stage `bare_oxygens`). Other low-valent carboxylates, such as copper and zinc paddlewheels, stay `unknown` at pH 7. A framework whose
  own paper shows that it survives is judged by that paper.
- Whether a framework was made is read from the paper behind its file. Files are matched to papers by the collections' tables, by the article number in
  the file name, or for some frameworks that rank high by the entry of the Crystallography Open Database for the same crystal, found by `bin/cod_check.py` (its cell must be the same
  number for number) or by hand. A file that is still without a paper gets that of another supplied file if both show the same crystal (`lattice.py`): the lattice must agree within 1 part in
  100,000 whatever setting each file is written in, the metals must be the same, and so must the framework or the carbon and nitrogen per metal, unless the lattice is not cubic. In this
  project 2,276 structures get a paper this way; with every cell made 0.1 % larger, so that only chance is left, 6 would. Papers that only compute structures and retracted ones (`no_proof_of_synthesis` in `config/screen.yaml`) prove nothing. A supporting file of an experimental paper can still be a model; that is not checked.
- The CSD MOF Collection lists files whose hydrogens it could not place reliably. Of 199 passing structures known only from such files, 191 carry the screen's own mark for missing hydrogens, for water without hydrogens or for
  disorder.
- Perchlorate, azide, silver acetylide and frameworks of benzenetristetrazolate raise a safety warning with its source (`energetic`), because such compounds have detonated. It says nothing about the frameworks that
  carry none; the warning covers only these four groups.
- `own_paper_mentions` points to abstracts that speak of water, acid or a change of the framework's shape. Nobody has read those papers for the screen, and no verdict uses the column.
- Structure files without a named paper stay `unknown` as to whether they were made, even if they carry a CSD refcode, unless another crystal of the
  same framework is named by a paper.
