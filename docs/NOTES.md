# Notes on single frameworks, files and sources

What came to light while the frameworks that rank high were checked, and does not fit into a table. Ranks are those of the run over all supplied files (`results/screen/all/ranking.csv`).
"Abstract" means that only the abstract was read. Nothing here changed a verdict unless it says so.

## Frameworks worth a second look before they are made

| Rank | Framework | What to know | Source |
| --- | --- | --- | --- |
| 2 | NU-1000 | In UMA's structure levulinic acid gives its proton to the dry node. That energy belongs to a reaction and not to adsorption from water | `binding_that_is_more_than_adsorption` |
| 4 | MIL-53(Al)-FA (aluminium fumarate) | No test in acid near pH 2 was found. The same holds for MOF-801 and MOF-303 | search of abstracts |
| 10, 18, 36, 38, 44, 49, 51 | UTSA-98, HEHROE, YUZPOA, YUZPEQ, MIXBIG, XEPRAO, ADATIK | A file without the water on their metals stands for them. In the complete file the two hydrogens of that water are drawn 0.49 to 1.16 A apart, and two hydrogens closer than 1.20 A count as a mistake (MOFChecker's limit). They probably stand too high | the supplied files |
| 11 | `c6ce00407e7_ASR` | A computer model. No one has made it | 10.1039/c6ce00407e |
| 12 | TUDPUH | Its zinc atoms hold hydride, and such bonds usually react with water. That is an inference; no test was found. The paper is probably 10.1126/science.adk5697, but no document ties the file to it | the supplied file |
| 20 | XERJOV01 | Another form of CYCU-3 (XERJOV, rank 240, 10.1039/c2ta00030j). The paper of this form was not found | OpenAlex |
| 24, 27 | `ja0c06605_si_006`, `_010` | Covalent organic frameworks that carry metal, not metal-organic frameworks in the usual sense | 10.1021/jacs.0c06605 |
| 25 | modified Cu-BTT | Frameworks of this family can detonate when dried and exposed to air | 10.1039/c8sc00971f, full text |
| 29 | PIBPIA | Its paper calls it unstable to heat, because the water on its metals leaves easily | 10.1021/ic0624773, abstract |
| 33 | DUT-158 | Layers held together by weak forces, and a file without the water on its copper | the supplied files, 10.1021/acs.chemmater.0c01059 |
| 42, 48, 151 | QUSSEF, QUSROO, QUSRUU | From a study of eleven frameworks, some of which contract suddenly when a gas fills them. Which of the three do was not looked up, and a rigid crystal cannot show it | 10.1039/d0sc03727c, abstract |
| 50 | Fe-HAF-1 | Its crystals are negatively charged above pH 4, although its iron centres are neutral | 10.1021/jacs.0c01626, abstract |
| 58 | CFA-2 | "Shows pronounced breathing effects" in liquids | 10.1039/c3dt32302a, abstract |
| 144 | Ni(bpb) | Moist gas (60 % humidity) hardly changes its uptake of thiophene. That is no test in water, so its stability stays unknown | 10.1021/cm902899t, abstract |
| 183 | SUHHAH | Vanadium(II), which air oxidises. In the complete file a nitrogen molecule sits on every metal; here it is taken off. Its paper is probably 10.1038/s41563-019-0597-8 | the supplied files |

Fourteen of the ranked frameworks are computer models. They carry the warning `hypothetical`.

## What stands behind "supported" and "unknown"

- **At pH 2.2** 43 ranked frameworks are supported: 36 by a test of the framework itself, 7 by a test of a sister with the same net and another metal or side group. **Near pH 7** it is 189: 157 and 32.
- **"Unknown" means that nothing was found**, not that nothing exists. The abstracts of the passing frameworks' own papers were searched, and further papers only for the benchmark frameworks and a few well-known ones.
  Most was read as an abstract; `stability_findings.csv` says for each finding how much was read.
- **Breakdowns are rarely reported.** Of 264 papers on single frameworks that say something about stability, 5 describe a breakdown and 25 leave it contested. Papers report what works, so "supported" is the easier verdict to reach.
- **BUT-33's** support near pH 7 is inferred from a test in 4 M NaOH, **437-MOF's** from being heated in boiling water, and **NU-1100's** rests on the title of its paper.
- **Iron(III) carboxylates disagree near neutral pH.** MIL-100(Fe) and MIL-53(Fe) collapse (10.1016/j.micromeso.2015.07.037, abstract), PCN-600 and Fe-HAF-1 are reported as stable. The class therefore supports no one.
- **Water-stable but not in the ranking.** 251 papers with supporting evidence have structures among the supplied files. For 113 of them no structure passes: 16 have only files that superimpose alternative atom
  positions, so they cannot be assessed, 36 are in review only, 32 fail and the rest are mixed.

## What the files leave open

- **Water on the metals.** 4,352 ranked frameworks are represented by a file that lost it. For about 1,640 of them the complete crystal is too narrow for HMF, for about 140 it has no room, about 870 pass with it but
  with more doubts, and about 940 are in review. For about 650 no supplied file holds more on the metals.
- **Uranium.** In 32 of the 117 ranked uranium frameworks a uranium atom has fewer than two oxygens at the short distance of a uranyl ion (below 1.95 A). For 16 of them another supplied file of the same crystal still
  has these oxygens, so the collection's own cleaning took them out, and their pores look wider than they are. The others may hold uranium(IV), which has no such oxygens.
- **One good file among bad ones.** In 319 ranked frameworks more of the supplied structures fail than pass. `structures.csv` lists all of them by `framework_id`.
- **Names.** UFORAL and UFORIT are MOF-1004 and MOF-1005, but the files do not say which is which (10.1021/jacs.8b05271). YEVRID is ZJNU-57 and CIGXIA is MIL-100(Fe).
- **MIL-53(Al) with naphthalenedicarboxylate** has a measured uptake but no matching crystal, because the paper's supplement does not say which of the acid's isomers was used (10.1021/acsami.6c13523).

## What the models showed on the way

- **Hydrogens.** See the choices in [SCREEN.md](SCREEN.md): X-ray files hold them too close to their atoms. That widens pores slightly and misleads UMA.
- **UMA's test on measured isotherms, repeated with normal hydrogens** (`dev/hydrogen_test.py isotherms`; the same code, limits and random numbers). In NU-1000 the slope at low concentration had come out 58 times
  too steep. It is now 3 times too steep, where 7 times is allowed. In ZIF-8 it was 4,200 times too flat and is now 7,700 times too flat, where 35 times is allowed. That is what had been written down before the run. The
  test asks for both frameworks, so UMA still fails it. The sampling has not settled for one of HMF's three shapes. That shape adds 0.7 % of the slope in NU-1000. In ZIF-8 it adds 57 %, which is far too little to
  explain the miss. `results/ml_isotherms.json` keeps the first result.
- **Places in the binding estimates** (`dev/start_test.py`). The queue relaxes the best of twenty places. Relaxing the five best instead changed six of eight energies by 3 kJ/mol at most and two by 8. Starting the weaker
  molecule from the hydrogen bond of the stronger one changed much more: in 437-MOF levulinic acid went from -59 to -78 kJ/mol beside HMF's -86, and in ERARUM HMF went from -72 to -101 beside levulinic acid's -101.
  The binding columns therefore say nothing about selectivity.
- **ERARUM's file lacks the hydrogens on its zirconium nodes**, and levulinic acid's hydrogen bond goes to such a bare oxygen. The queue's report names the other frameworks with that problem.
- **Dispersion** makes up 41 to 96 % of the DFT attraction in the six geometries of the CP2K comparison. A method without it could not judge these frameworks.
- **Filled pores.** The classical model reaches 323 mg/g in ZIF-8 where 466 were measured, and 193 against 230 in NU-1000.
- **Second charges.** Water affinities from PACMAN's and from EQeq's charges agree poorly in their order: Kendall's tau is 0.26 over 109 frameworks of the original screen, and 0.25 with the unconverged sums of the package
  that it used. MIL-53(Al) (`2019[Al][bpq]3[ASR]3`) gets no converged EQeq charges, and uranium and thorium get none at all.
- **PACMAN** gives charges that differ by up to 0.004 e from run to run unless its random numbers are fixed. They are fixed here.
- **HMF's shape.** PubChem's 3D structure lies within 0.13 A of the most stable shape found here.
- **Four entries of the original screen** were rejected at first because a porphyrin's charge was counted as -4 instead of -2: `2017[Fe][nan]3[ASR]1`, `2017[In][sea]3[ASR]1`, `2024[Zn][nan]2[ASR]1` and
  `2023[Sr][nan]3[ION]1`. The original pipeline was left as it is; the comparison in the large report explains each.
