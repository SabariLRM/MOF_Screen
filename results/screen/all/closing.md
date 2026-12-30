# End of the run

## 1. Collections

| collection | folder | CIFs | provenance |
|---|---|---|---|
| single entries of the Crystallography Open Database | `data/benchmark_cif` | 3 | resolved |
| CoRE MOF 2024, public release | `data/coremof2024` | 8,300 | resolved |
| hMOF, random sample of 20 (validation) | `data/hmof_sample` | 20 | resolved |
| CoRE MOF 2024, part derived from the CSD | `dataset/CSD-modified` | 20,276 | resolved |
| CSD MOF Collection | `dataset/CSD_MOF_Collection` | 15,450 | resolved |
| CSD MOF Collection | `dataset/CSD_MOF_Collection-2` | 16,666 | resolved |
| undocumented set laid out like CoRE MOF 2024 | `dataset/SI` | 9,256 | unresolved |
| LitMOF-DB (CCDC release) | `dataset/litmof_db_ccdc` | 191,000 | resolved |

## 2. Files and structures

260,971 CIFs, 252,665 distinct contents, 185,274 distinct structures. 75,697 files repeat a structure; 21,485 structures occur in more than one collection.

## 3. Results

|  | PASS | FAIL | REVIEW | COULD NOT ASSESS |
|---|---|---|---|---|
| all collections | 19,359 | 138,734 | 24,699 | 2,482 |
| all collections, pH 2.2 | 8,455 | 160,463 | 13,874 | 2,482 |
| all collections, pH 7 | 19,341 | 138,764 | 24,687 | 2,482 |
| single entries of the Crystallography Open Database (benchmark_cif) | 2 | 0 | 0 | 1 |
| CoRE MOF 2024, public release (coremof2024) | 1,570 | 1,364 | 924 | 1,655 |
| hMOF, random sample of 20 (validation) (hmof_sample) | 4 | 11 | 5 | 0 |
| CoRE MOF 2024, part derived from the CSD (CSD-modified) | 3,855 | 6,942 | 2,971 | 223 |
| CSD MOF Collection (CSD_MOF_Collection) | 4,146 | 5,365 | 2,937 | 522 |
| CSD MOF Collection (CSD_MOF_Collection-2) | 4,376 | 5,659 | 3,164 | 801 |
| undocumented set laid out like CoRE MOF 2024 (SI) | 1,781 | 1,648 | 1,040 | 1,655 |
| LitMOF-DB (CCDC release) (litmof_db_ccdc) | 15,942 | 131,769 | 21,885 | 48 |

## 4. Recommended experimental testing order

12,228 frameworks. The first 50 are here and all of them in `ranking.csv`, each with its source files and collections.

| rank | framework | made? | pH 2.2 / pH 7 | tier | source |
|---|---|---|---|---|---|
| 1 | ZIF-8 | made | FAIL / PASS | 2 | coremof2024: 2011[Zn][sod]3[ASR]3.cif |
| 2 | NU-1000 | made | PASS / PASS | 7 | benchmark_cif: NU-1000_as_measured.cif |
| 3 | CAU-23(Al) | made | PASS / PASS | 10 | litmof_db_ccdc: ZOVHUQ.cif |
| 4 | MIL-53(Al)-FA | made | PASS / PASS | 39 | CSD-modified: 2015[Al][bpq]3[ASR]1.cif |
| 5 | ZIF-90 | made | FAIL / PASS | 20 | litmof_db_ccdc: YESYON.cif |
| 6 | ERARUM | made | PASS / PASS | 1 | CSD_MOF_Collection-2: erarum_P1_H.cif |
| 7 | ADATEG | made | FAIL / PASS | 1 | CSD-modified: 2012[Cu][nts]3[ASR]2.cif |
| 8 | BUT-33 | made | PASS / PASS | 1 | litmof_db_ccdc: LUVNUO.cif |
| 9 | NU-1100 | made | PASS / PASS | 1 | CSD_MOF_Collection-2: bolzin_P1.cif |
| 10 | UTSA-98 | made | FAIL / PASS | 1 | CSD-modified: 2021[Cu][lvt]3[ASR]1.cif |
| 11 | c6ce00407e7_ASR_pacman | hypothetical | FAIL / PASS | 1 | coremof2024: c6ce00407e7_ASR_pacman.cif |
| 12 | TUDPUH | unknown | FAIL / PASS | 1 | CSD_MOF_Collection-2: tudpuh_P1.cif |
| 13 | CAVPUM | made | FAIL / PASS | 1 | litmof_db_ccdc: CAVPUM.cif |
| 14 | MOF-399 | made | FAIL / PASS | 1 | CSD-modified: BAZGAM_ASR_pacman.cif |
| 15 | HAFTOZ | made | PASS / PASS | 1 | CSD-modified: HAFTOZ_ASR_pacman.cif |
| 16 | JEGXAX | made | FAIL / PASS | 1 | litmof_db_ccdc: JEGXAX.cif |
| 17 | cg500175k_si_001_ASR_pacman | made | FAIL / PASS | 1 | coremof2024: 2014[Cu][tbo]3[ASR]2.cif |
| 18 | HEHROE | made | FAIL / PASS | 1 | CSD-modified: 2018[Cu][iab]3[ASR]1.cif |
| 19 | TUHDUY | made | FAIL / PASS | 1 | CSD-modified: 2020[Cu][pts]3[ASR]3.cif |
| 20 | XERJOV01 | unknown | PASS / PASS | 1 | litmof_db_ccdc: XERJOV01.cif |
| 21 | MAHCEG | made | FAIL / PASS | 1 | litmof_db_ccdc: MAHCEG.cif |
| 22 | MOF-HTB' | made | FAIL / PASS | 1 | litmof_db_ccdc: NIBJAK.cif |
| 23 | RUKDOS | made | PASS / PASS | 1 | CSD_MOF_Collection-2: rukdos_P1.cif |
| 24 | ja0c06605_si_006_ASR_pacman | made | PASS / PASS | 1 | coremof2024: ja0c06605_si_006_ASR_pacman.cif |
| 25 | modified Cu-BTT | made | FAIL / PASS | 1 | CSD-modified: BOWNUY_ASR_pacman.cif |
| 26 | NOTT-110 | made | FAIL / PASS | 1 | CSD-modified: 2009[Cu][nbo]3[ASR]1.cif |
| 27 | ja0c06605_si_010_ASR_pacman | made | PASS / PASS | 1 | coremof2024: ja0c06605_si_010_ASR_pacman.cif |
| 28 | CZJ-10 | made | FAIL / PASS | 1 | CSD-modified: 2017[Cu][pto]3[ASR]1.cif |
| 29 | PIBPIA | made | FAIL / PASS | 1 | litmof_db_ccdc: PIBPIA.cif |
| 30 | DANWAS | unknown | FAIL / PASS | 1 | litmof_db_ccdc: DANWAS.cif |
| 31 | XAHQAA | made | FAIL / PASS | 1 | litmof_db_ccdc: XAHQAA.cif |
| 32 | 437-MOF | made | PASS / PASS | 1 | litmof_db_ccdc: PODGEW.cif |
| 33 | DUT-158 | made | FAIL / PASS | 1 | CSD-modified: 2020[Cu][kgm]2[ASR]3.cif |
| 34 | MIXBEC | made | FAIL / PASS | 1 | CSD-modified: 2014[Cu][ssb]3[ASR]1.cif |
| 35 | AVAJUE02 | made | FAIL / PASS | 1 | litmof_db_ccdc: AVAJUE02.cif |
| 36 | YUZPOA | made | FAIL / PASS | 1 | litmof_db_ccdc: YUZPOA.cif |
| 37 | UTSA-110a | made | FAIL / PASS | 1 | coremof2024: adma201704792-sup-0002-s2_ASR_pacman.cif |
| 38 | YUZPEQ | made | FAIL / PASS | 1 | litmof_db_ccdc: YUZPEQ.cif |
| 39 | VABKER | unknown | FAIL / PASS | 1 | litmof_db_ccdc: VABKER.cif |
| 40 | CAJQIP | unknown | FAIL / PASS | 1 | CSD-modified: CAJQIP_ASR_pacman.cif |
| 41 | FIBKEI | unknown | FAIL / PASS | 1 | CSD-modified: FIBKEI_ASR_pacman.cif |
| 42 | QUSSEF | made | FAIL / PASS | 1 | litmof_db_ccdc: QUSSEF.cif |
| 43 | MIL-100(Al) | made | PASS / PASS | 1 | coremof2024: cm901983a_si_001_ASR_pacman.cif |
| 44 | MIXBIG | made | FAIL / PASS | 1 | CSD-modified: 2014[Cu][nbo]3[ASR]2.cif |
| 45 | OKABEI | unknown | FAIL / PASS | 1 | CSD-modified: OKABEI_ASR_pacman.cif |
| 46 | NECGOV | unknown | FAIL / PASS | 1 | litmof_db_ccdc: NECGOV.cif |
| 47 | REZXOK | unknown | PASS / PASS | 1 | litmof_db_ccdc: REZXOK.cif |
| 48 | QUSROO | made | FAIL / PASS | 1 | litmof_db_ccdc: QUSROO.cif |
| 49 | XEPRAO | unknown | FAIL / PASS | 1 | litmof_db_ccdc: XEPRAO.cif |
| 50 | Fe-HAF-1 | made | PASS / PASS | 1 | coremof2024: 2020[Fe][tbo]3[ASR]1.cif |

## 5. Heavy calculations, kJ/mol (UNVALIDATED BINDING ESTIMATE)

| rank | framework | UMA, HMF | UMA, levulinic acid | UMA, water | DFT, HMF | DFT, levulinic acid | DFT, water |
|---|---|---|---|---|---|---|---|
| 1 | ZIF-8 | -68 | -69 | -26 | -72 | -74 | -27 |
| 2 | NU-1000 | -117 | -187 | -88 | not applicable | not applicable | not applicable |
| 3 | CAU-23(Al) | -120 | -124 | -53 | -124 | -122 | -51 |
| 4 | MIL-53(Al)-FA | -129 | -126 | -48 | -119 | -112 | -43 |
| 5 | ZIF-90 | -106 | -108 | -55 | -117 | -114 | -56 |
| 6 | ERARUM | -72 | -101 | -49 | not applicable | not applicable | not applicable |
| 7 | ADATEG | not applicable | not applicable | not applicable | not applicable | not applicable | not applicable |
| 8 | BUT-33 | -70 | -85 | -25 | not applicable | not applicable | not applicable |
| 9 | NU-1100 | not applicable | not applicable | not applicable | not applicable | not applicable | not applicable |
| 10 | UTSA-98 | -61 | -64 | -39 | not applicable | not applicable | not applicable |
| 11 | c6ce00407e7_ASR_pacman | not applicable | not applicable | not applicable | not applicable | not applicable | not applicable |
| 12 | TUDPUH | -45 | -48 | -30 | not applicable | not applicable | not applicable |
| 13 | CAVPUM | -81 | -76 | -37 | not applicable | not applicable | not applicable |
| 14 | MOF-399 | -57 | -52 | -32 | not applicable | not applicable | not applicable |
| 15 | HAFTOZ | -71 | -64 | -37 | not applicable | not applicable | not applicable |
| 16 | JEGXAX | -85 | -77 | -34 | not applicable | not applicable | not applicable |
| 17 | cg500175k_si_001_ASR_pacman | -68 | -65 | -40 | not applicable | not applicable | not applicable |
| 18 | HEHROE | -72 | -83 | -39 | not applicable | not applicable | not applicable |
| 19 | TUHDUY | -74 | -80 | -39 | not applicable | not applicable | not applicable |
| 20 | XERJOV01 | -84 | -84 | -38 | not applicable | not applicable | not applicable |
| 21 | MAHCEG | -106 | -96 | -73 | not applicable | not applicable | not applicable |
| 22 | MOF-HTB' | not applicable | not applicable | not applicable | not applicable | not applicable | not applicable |
| 23 | RUKDOS | -68 | -66 | -33 | not applicable | not applicable | not applicable |
| 24 | ja0c06605_si_006_ASR_pacman | -72 | -64 | -30 | not applicable | not applicable | not applicable |
| 25 | modified Cu-BTT | -70 | -63 | -28 | not applicable | not applicable | not applicable |
| 26 | NOTT-110 | -77 | -89 | -42 | not applicable | not applicable | not applicable |
| 27 | ja0c06605_si_010_ASR_pacman | not applicable | not applicable | not applicable | not applicable | not applicable | not applicable |
| 28 | CZJ-10 | not applicable | -68 | not applicable | not applicable | not applicable | not applicable |
| 29 | PIBPIA | -97 | -91 | -71 | not applicable | not applicable | not applicable |
| 30 | DANWAS | -112 | -119 | -88 | -129 | -126 | -97 |
| 31 | XAHQAA | -69 | -86 | -46 | not applicable | not applicable | not applicable |
| 32 | 437-MOF | -86 | -59 | -36 | not applicable | not applicable | not applicable |
| 33 | DUT-158 | -91 | -100 | -32 | not applicable | not applicable | not applicable |
| 34 | MIXBEC | -88 | -85 | -42 | not applicable | not applicable | not applicable |
| 35 | AVAJUE02 | -85 | -83 | -55 | not applicable | not applicable | not applicable |
| 36 | YUZPOA | -153 | -154 | -80 | not applicable | not applicable | not applicable |
| 37 | UTSA-110a | -92 | -90 | -45 | not applicable | not applicable | not applicable |
| 38 | YUZPEQ | -115 | -177 | -79 | not applicable | not applicable | not applicable |
| 39 | VABKER | -93 | -125 | -56 | not applicable | not applicable | not applicable |
| 40 | CAJQIP | -87 | -111 | -41 | not applicable | not applicable | not applicable |
| 41 | FIBKEI | -86 | -85 | -41 | not applicable | not applicable | not applicable |
| 42 | QUSSEF | not applicable | not applicable | not applicable | not applicable | not applicable | not applicable |
| 43 | MIL-100(Al) | not applicable | not applicable | not applicable | not applicable | not applicable | not applicable |
| 44 | MIXBIG | -86 | -89 | -41 | not applicable | not applicable | not applicable |
| 45 | OKABEI | -90 | -107 | not run | not run | not run | not run |

**UMA against DFT.** In 15 energies of 5 ranked frameworks UMA is off by 8.0 kJ/mol (root mean square), 16.7 at most. The limit it was held to in ZIF-8 and UiO-66 is 5.7, so the agreement found there does not hold in general. The lead of HMF over levulinic acid is off by 6.0 kJ/mol in 5 frameworks at the same places; which places are found matters more.

The queue relaxes only the best of twenty places that the classical model proposes, and that can miss a much better one. In two of the frameworks where HMF and levulinic acid differ most, the weaker molecule was started again from the hydrogen bond that the other had found (`dev/start_test.py`). It gained 20 and 29 kJ/mol: in 437-MOF HMF's lead fell from 27 to 8 kJ/mol, and in ERARUM levulinic acid's lead of 29 vanished. An energy here can therefore be too weak by as much, and the difference between two molecules says nothing about selectivity.

## 6. How far the heavy queue came

Highest rank with every job finished: 44. Next: rank 45, S350300fe8817135, bind water. It stopped because the time set for it (6 h) was used up.

## 7. What is missing or uncertain

- 2,482 structures could not be assessed (`not_assessed.csv`), and every passing framework has a rank.
- Stability in water is unknown for 43,492 structures that reached that check (`unknown_stability.csv`).
- Unresolved provenance: undocumented set laid out like CoRE MOF 2024. No README, table or licence came with it. File names are those of CoRE MOF 2024's supporting-information part.
- GCMC and MD are not in the queue, because a model has to pass every test against measured isotherms first. The classical model misses the first slope of both measured HMF isotherms (ZIF-8 and NU-1000). With the pores filled, as they were in the experiments, the classical model passes on ZIF-8 and fails on NU-1000, where HMF binds 13 times too strongly.
- At pH 7 levulinic acid is the levulinate ion. A single ion in a periodic cell needs a counterion or a charge correction, and neither UMA's task nor the classical model was tested for ions.
- No binding energy has been validated, and the order is not a prediction of uptake.

## 8. Validation

**CoRE MOF 2024.** All 1,472 entries of the original screen were read again from their CIFs and put through the new checks. The original pipeline passed 291 at pH 2.2 and 786 at pH 7; the new checks pass 303 and 781. The two are **not the same**, because the brief for this command changed several rules. Limits were not moved to bring them together.

| reason | pH 2.2 | pH 7 |
|---|---|---|
| same verdict | 1337 | 1129 |
| MOFChecker | 0 | 1 |
| charge rule | 12 | 34 |
| disorder | 1 | 1 |
| flexibility | 3 | 12 |
| hydrogens or ions misdrawn | 1 | 1 |
| ions missing | 4 | 10 |
| parts apart | 7 | 12 |
| placement search | 1 | 2 |
| review margin | 74 | 228 |
| stability | 14 | 18 |
| structure check | 2 | 2 |
| unbound molecules | 16 | 22 |

Every differing entry is listed with its explanation in `validation/core2024_differences.csv`. Unexplained: none.

Pore sizes: 100 entries drawn at random were run through Zeo++ at full accuracy and compared with the limiting diameter CoRE tabulates. Median difference 0.0000 A; 92 agree within 0.01 A and 100 within 0.1 A. Of the 322 entries whose opening lies close to one of the limits, 321 agree within 0.1 A.

**The same entries beside the other collections.** The comparison above judges each entry by its own file. In the full run other collections add what they know about the same crystals, for example that ions or other parts were taken out of a file, and files that repeat a structure share one verdict. Then 278 entries pass at pH 2.2 and 706 at pH 7, against 303 and 781 on their own. By reason, at pH 7: review margin 228, ions missing 87, charge rule 46, unbound molecules 22, stability 18, flexibility 14, parts apart 5, placement search 2, structure check 2, MOFChecker 1, hydrogens or ions misdrawn 1, disorder 1. Every difference from the original verdicts is explained in `validation/core2024_full_run_differences.csv`. Unexplained: none.

**hMOF.** hMOF, hypothetical MOFs assembled by computer (Wilmer 2012, DOI 10.1038/nchem.1192), served by MOFX-DB (Bobbitt 2023, DOI 10.1021/acs.jced.2c00583), version dc8a0295db, read on 2026-12-29; 690 pages of 200 entries listed on that day. Licence: none stated on the pages read; the site asks to be cited. 20 entries were drawn at random (seed 20261229) and fetched one by one; the database itself was not downloaded. 20 distinct structures, 20 hypothetical, 0 made.

Verdicts: 11 FAIL, 4 PASS, 5 REVIEW. The database tabulates pore sizes of its own; they were used only for this comparison. All tabulated values of this sample end in .25 or .75: they come in steps of 0.5 A, so agreement within half a step, 0.25 A, is as good as this check gets. **Largest cavities agree:** median difference 0.22 A, 13 of 20 within half a step. **Limiting diameters do not:** median 1.25 A, largest 4.19 A, 5 of 20 within half a step, and the table's value is mostly the larger one. The pages read do not say how the table was computed, so this difference stays **unexplained**. Zeo++ as used here reproduces CoRE MOF 2024's limiting diameters. `validation/second_database.csv` lists every entry.

## 9. Protected files and original CIFs

2026-12-30 14:15

- pass: files, structures, checks and ranks add up
- pass: UMA's code, weights and geometries and the CP2K inputs and outputs have the recorded SHA-256
- pass: the baseline results have the recorded SHA-256
- pass: all 260,971 source CIFs hashed again, none changed
- pass: 300 random structures settled by a quick Zeo++ value were run again at full accuracy, and every verdict stood
- pass: every entry of the original screen has its old verdict or a reason why not (`validation/core2024_full_run_differences.csv`)
- note: files that count as duplicates take the pore verdict of one of them. Of 300 random ones whose opening lies close to a limit, 11 would have got another verdict on their own (3 fail instead of review, 3 review instead of pass, 3 pass instead of review, 2 review instead of fail).
- note: Zeo++ takes hydrogens where the file has them. X-rays place them about 0.14 A too close to their atoms, so openings read slightly wide. 2,291 ranked frameworks pass by less than 0.3 A. Of 300 random ones, 83 would be narrower than HMF with the bond lengths from neutron diffraction (10.1107/S0108768110012048), and would be in review. That makes about 630 of all ranked frameworks.
