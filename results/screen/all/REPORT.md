# Screening of supplied MOF structures for recovering HMF from water

The order below is a **recommended experimental testing order**. It is not a prediction of which framework adsorbs best: no model here has passed every test against measured isotherms of HMF, and none enters the order.

## Summary

|  | count |
|---|---|
| CIF files | 260,971 |
| distinct file contents | 252,665 |
| distinct structures | 185,274 |
| files that repeat a structure | 75,697 |
| structures found in more than one collection | 21,485 |
| PASS | 19,359 |
| FAIL | 138,734 |
| REVIEW | 24,699 |
| COULD NOT ASSESS | 2,482 |
| reached the stability check, stability unknown | 43,492 |
| made (a paper or database entry reports the crystal) | 22,042 |
| of these, the paper is known from another supplied file that shows the same crystal | 2,276 |
| hypothetical | 38 |
| not established whether made | 163,194 |
| passing frameworks in the ranking (several structures of one framework count once) | 12,228 |
| passing frameworks without a rank, because a calculation is missing | 0 |

The overall status is the better of the two operating cases; where they differ, `status_differs_because` in the tables says how.

|  | pH 2.2 (as received) | pH 7 (neutralised) |
|---|---|---|
| PASS | 8,455 | 19,341 |
| FAIL | 160,463 | 138,764 |
| REVIEW | 13,874 | 24,687 |
| COULD NOT ASSESS | 2,482 | 2,482 |

### Collections

| collection | CIFs | distinct structures | also elsewhere | PASS | FAIL | REVIEW | COULD NOT ASSESS | ranked | provenance |
|---|---|---|---|---|---|---|---|---|---|
| single entries of the Crystallography Open Database | 3 | 3 | 2 | 2 | 0 | 0 | 1 | 1 | resolved |
| CoRE MOF 2024, public release | 8,300 | 5,513 | 5,513 | 1,570 | 1,364 | 924 | 1,655 | 821 | resolved |
| hMOF, random sample of 20 (validation) | 20 | 20 | 0 | 4 | 11 | 5 | 0 | 4 | resolved |
| CoRE MOF 2024, part derived from the CSD | 20,276 | 13,991 | 6,944 | 3,855 | 6,942 | 2,971 | 223 | 1,897 | resolved |
| CSD MOF Collection, v601 | 15,450 | 12,970 | 12,874 | 4,146 | 5,365 | 2,937 | 522 | 2,704 | resolved |
| CSD MOF Collection, v602 | 16,666 | 14,000 | 12,942 | 4,376 | 5,659 | 3,164 | 801 | 2,878 | resolved |
| undocumented set laid out like CoRE MOF 2024 | 9,256 | 6,124 | 5,697 | 1,781 | 1,648 | 1,040 | 1,655 | 935 | unresolved |
| LitMOF-DB (CCDC release) | 191,000 | 169,644 | 14,504 | 15,942 | 131,769 | 21,885 | 48 | 10,631 | resolved |

## What each check did

The checks run from the cheapest to the dearest, and a structure leaves at its first definitive failure. Only these checks can reject.

**pH 2.2**

| check | entering | pass | fail | review | not assessed | skipped |
|---|---|---|---|---|---|---|
| A CIF validity and supported elements | 185,274 | 185,195 | 79 | 0 | 0 | 0 |
| B structural validity | 185,195 | 165,866 | 5,434 | 11,417 | 2,478 | 79 |
| C formula and charge balance | 177,283 | 146,464 | 15,315 | 15,504 | 0 | 7,991 |
| D pore opening | 161,968 | 30,275 | 111,710 | 19,979 | 4 | 23,306 |
| E continuous channels | 50,254 | 30,275 | 0 | 19,979 | 0 | 135,020 |
| F HMF fit | 50,254 | 44,216 | 5,866 | 172 | 0 | 135,020 |
| G stability in water at the feed's pH | 44,388 | 22,329 | 22,059 | 0 | 0 | 140,886 |

**pH 7**

| check | entering | pass | fail | review | not assessed | skipped |
|---|---|---|---|---|---|---|
| A CIF validity and supported elements | 185,274 | 185,195 | 79 | 0 | 0 | 0 |
| B structural validity | 185,195 | 165,866 | 5,434 | 11,417 | 2,478 | 79 |
| C formula and charge balance | 177,283 | 146,464 | 15,315 | 15,504 | 0 | 7,991 |
| D pore opening | 161,968 | 30,275 | 111,710 | 19,979 | 4 | 23,306 |
| E continuous channels | 50,254 | 30,275 | 0 | 19,979 | 0 | 135,020 |
| F HMF fit | 50,254 | 44,216 | 5,866 | 172 | 0 | 135,020 |
| G stability in water at the feed's pH | 44,388 | 44,028 | 360 | 0 | 0 | 140,886 |

- **D** compares Zeo++'s limiting diameter with HMF's narrowest width, 4.14 A. Up to 1 A below goes to review. That margin is a judgement call, not a physical constant.
- **Duplicates**: files that count as duplicates take the pore verdict of one of them. Of 300 random ones whose opening lies close to a limit, 11 would have got another verdict on their own (3 fail instead of review, 3 review instead of pass, 3 pass instead of review, 2 review instead of fail).
- **Hydrogens**: Zeo++ takes hydrogens where the file has them. X-rays place them about 0.14 A too close to their atoms, so openings read slightly wide. 2,291 ranked frameworks pass by less than 0.3 A. Of 300 random ones, 83 would be narrower than HMF with the bond lengths from neutron diffraction (10.1107/S0108768110012048), and would be in review. That makes about 630 of all ranked frameworks.
- **F** makes 100,000 and if needed 1,000,000 random placements of each HMF conformer. Running out is a failure within that budget, not a proof.
- **B** sends chains, layers and cages to review if they do not touch each other in the file: the space between them is then not shown to be a pore. 3,499 structures are in review for this alone.
- **C** sends a file to review if ions that balance its framework are missing from it. That is so if its collection, its own paper or most crystals of the framework say that it is charged, if another file of the same crystal still holds the ions, or if its atoms have no room for the hydrogens that could balance the formula instead (3,760 structures in review for this alone). The same holds if another source shows that a metal-bearing part of the crystal is missing (58). The complete files are judged by themselves.
- **G** fails a framework only on published breakdown in water at the feed's pH. Unknown stability is not a failure and not a confirmation; see `unknown_stability.csv`.
- Published evidence that a framework opens for molecules of this size turns a failure of the rigid crystal at D, E or F into a pass, marked `flexibility_override`. Where a framework is published as one that opens, but only for smaller guests, the failure becomes a review: 213 structures.

## The first ten to test

By the overall order, which takes a framework that passes at either pH:

| rank | framework | metals | opening (A) | room (mg/g) | stability in water, pH 2.2 / pH 7 | warnings |
|---|---|---|---|---|---|---|
| 1 | ZIF-8 | Zn | 3.41 | 173 | degrades / contested | none |
| 2 | NU-1000 | Zr | 28.32 | 743 | supported / supported | open node |
| 3 | CAU-23(Al) | Al | 6.06 | 156 | contested / supported | none |
| 4 | MIL-53(Al)-FA | Al | 5.36 | 37 | unknown / supported | none |
| 5 | ZIF-90 | Zn | 3.13 | 103 | degrades / supported | none |
| 6 | ERARUM | Zr | 11.11 | 1,129 | unknown / unknown | charge |
| 7 | ADATEG | Cu | 13.34 | 1,814 | degrades / unknown | bare metal, stripped water, amines, one source |
| 8 | BUT-33 | Ni | 18.13 | 1,250 | unknown / supported | bare metal, toxic |
| 9 | NU-1100 | Zr | 7.76 | 746 | unknown / supported | one source, charge |
| 10 | UTSA-98 | Cu | 10.19 | 1,191 | degrades / unknown | bare metal, stripped water |

Only frameworks that pass at pH 2.2, where the feed is acidic as it comes. This is the list to use if the stream is not neutralised:

| rank | framework | metals | opening (A) | room (mg/g) | stability in water, pH 2.2 / pH 7 | warnings |
|---|---|---|---|---|---|---|
| 1 | NU-1000 | Zr | 28.32 | 743 | supported / supported | open node |
| 2 | CAU-23(Al) | Al | 6.06 | 156 | contested / supported | none |
| 3 | MIL-53(Al)-FA | Al | 5.36 | 37 | unknown / supported | none |
| 4 | ERARUM | Zr | 11.11 | 1,129 | unknown / unknown | charge |
| 5 | BUT-33 | Ni | 18.13 | 1,250 | unknown / supported | bare metal, toxic |
| 6 | NU-1100 | Zr | 7.76 | 746 | unknown / supported | one source, charge |
| 7 | HAFTOZ | Ni | 7.52 | 534 | unknown / unknown | toxic, charge |
| 8 | MOF-1004 or MOF-1005 | Zr | 13.50 | 905 | unknown / unknown | charge, structure |
| 9 | BIBXOB | Ni | 7.99 | 912 | unknown / unknown | toxic, charge |
| 10 | KOPJUX | Zr | 9.36 | 788 | unknown / unknown | charge |

The same order, but only frameworks that a paper reports as made and that are published as surviving in acid like the feed's: in strong acid, or over a range of pH that includes 2.2 (43 here). The others are not worse, only less known: they need a synthesis or a stability test first. A sibling is another framework of the same series, such as one with another metal or a longer linker.

| rank | framework | metals | opening (A) | room (mg/g) | made in | survives acid | tested on | tested at pH | at pH 7 | warnings |
|---|---|---|---|---|---|---|---|---|---|---|
| 2 | NU-1000, already tested with HMF | Zr | 28.32 | 743 | [10.1039/c8ce00455b](https://doi.org/10.1039/c8ce00455b) | [10.1021/jacs.8b02089](https://doi.org/10.1021/jacs.8b02089) | this framework | stomach acid | PASS | open node |
| 50 | Fe-HAF-1 | Fe | 8.92 | 781 | [10.1021/jacs.0c01626](https://doi.org/10.1021/jacs.0c01626) | [10.1021/jacs.0c01626](https://doi.org/10.1021/jacs.0c01626) | this framework | 1 to 14 | PASS | charge |
| 62 | PCN-600(Co) | Fe Co | 25.55 | 1,218 | [10.1021/ja507269n](https://doi.org/10.1021/ja507269n) | [10.1021/ja507269n](https://doi.org/10.1021/ja507269n) | this framework | 2 to 11 | PASS | bare metal, stripped water, toxic, charge, structure |
| 199 | PCN-600(Fe) | Fe | 23.18 | 1,159 | [10.1021/ja507269n](https://doi.org/10.1021/ja507269n) | [10.1021/ja507269n](https://doi.org/10.1021/ja507269n) | this framework | 2 to 11 | PASS | bare metal, stripped water, charge, structure |
| 251 | SOZHUN | Zr | 11.42 | 461 | [10.1021/jacs.0c00637](https://doi.org/10.1021/jacs.0c00637) | [10.1021/jacs.0c00637](https://doi.org/10.1021/jacs.0c00637) | this framework | strong acid to weak base | PASS | one source, charge |
| 564 | ZUKXIP | Zr | 7.83 | 421 | [10.1021/jacs.0c00637](https://doi.org/10.1021/jacs.0c00637) | [10.1021/jacs.0c00637](https://doi.org/10.1021/jacs.0c00637) | this framework | strong acid to weak base | PASS | open node |
| 578 | IXASOS | Zr | 13.24 | 704 | [10.1039/d1fd00014d](https://doi.org/10.1039/d1fd00014d) | [10.1039/d1fd00014d](https://doi.org/10.1039/d1fd00014d) | this framework | boiling water, acid and base | PASS | bare metal, open node |
| 600 | MIL-101(Cr) | Cr | 14.05 | 829 | [10.1126/science.1116275](https://doi.org/10.1126/science.1116275) | [10.1016/j.micromeso.2015.11.055](https://doi.org/10.1016/j.micromeso.2015.11.055) | this framework | acids and bases, pH not given | PASS | bare metal, stripped water, one source, charge |
| 711 | one of PCN-228 to PCN-230 | Zr Ni | 8.74 | 887 | [10.1021/ja5111317](https://doi.org/10.1021/ja5111317) | [10.1021/ja5111317](https://doi.org/10.1021/ja5111317) | a sibling | 0 to 12 | PASS | bare metal, stripped water, toxic, one source |
| 863 | JOHDIW | Zr | 15.15 | 725 | [10.1021/jacs.9b02294](https://doi.org/10.1021/jacs.9b02294) | [10.1021/jacs.9b02294](https://doi.org/10.1021/jacs.9b02294) | this framework | acid and base | PASS | open node, charge |

The same order, but only frameworks that a paper reports as made and that are published as surviving in water near pH 7 (188 here).

| rank | framework | metals | opening (A) | room (mg/g) | made in | survives water | tested on | tested at pH | at pH 2.2 | warnings |
|---|---|---|---|---|---|---|---|---|---|---|
| 2 | NU-1000, already tested with HMF | Zr | 28.32 | 743 | [10.1039/c8ce00455b](https://doi.org/10.1039/c8ce00455b) | [10.1039/c4cc02401j](https://doi.org/10.1039/c4cc02401j) | this framework | water | PASS | open node |
| 3 | CAU-23(Al), already tested with HMF | Al | 6.06 | 156 | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) | [10.1038/s41467-019-10960-0](https://doi.org/10.1038/s41467-019-10960-0) | this framework | water and water vapour | PASS | none |
| 4 | MIL-53(Al)-FA, already tested with HMF | Al | 5.36 | 37 | [10.1002/anie.201410459](https://doi.org/10.1002/anie.201410459) | [10.1039/c8dt04688c](https://doi.org/10.1039/c8dt04688c) | this framework | water vapour | PASS | none |
| 5 | ZIF-90, already tested with HMF | Zn | 3.13 | 103 | [10.1021/jacs.7b10897](https://doi.org/10.1021/jacs.7b10897) | [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017) | this framework | water | FAIL | none |
| 8 | BUT-33 | Ni | 18.13 | 1,250 | [10.1021/jacs.0c05074](https://doi.org/10.1021/jacs.0c05074) | [10.1021/jacs.0c05074](https://doi.org/10.1021/jacs.0c05074) | this framework | 4 M NaOH | PASS | bare metal, toxic |
| 9 | NU-1100 | Zr | 7.76 | 746 | [10.1002/chem.201402895](https://doi.org/10.1002/chem.201402895) | [10.1002/chem.201402895](https://doi.org/10.1002/chem.201402895) | this framework | water | PASS | one source, charge |
| 32 | 437-MOF | In | 26.35 | 498 | [10.1039/c4ta00963k](https://doi.org/10.1039/c4ta00963k) | [10.1039/c4ta00963k](https://doi.org/10.1039/c4ta00963k) | this framework | water | PASS | scarce |
| 43 | MIL-100(Al), already tested with HMF | Al | 11.36 | 501 | [10.1021/cm901983a](https://doi.org/10.1021/cm901983a) | [10.3390/nano12122092](https://doi.org/10.3390/nano12122092) | this framework | water vapour | PASS | bare metal, stripped water, charge |
| 50 | Fe-HAF-1 | Fe | 8.92 | 781 | [10.1021/jacs.0c01626](https://doi.org/10.1021/jacs.0c01626) | [10.1021/jacs.0c01626](https://doi.org/10.1021/jacs.0c01626) | this framework | 1 to 14 | PASS | charge |
| 54 | Ru-HKUST-1 | Ru | 6.80 | 231 | [10.1021/acs.chemmater.0c01944](https://doi.org/10.1021/acs.chemmater.0c01944) | [10.1021/acs.chemmater.0c01944](https://doi.org/10.1021/acs.chemmater.0c01944) | this framework | water | PASS | bare metal, stripped water, toxic, scarce, structure |

The first ten of the overall order in detail:

### 1. ZIF-8

- **Source:** coremof2024, `2011[Zn][sod]3[ASR]3.cif`; 34 source files; identifier S7b98d0a0ffad766; formula C8H10N4Zn.
- **Made?** made. The crystal structure was reported in 10.1021/ja202154j; its collection's table names the paper.
- **Place:** rank 1 by measured HMF uptake; unweighted tier 2; rank 2604 by the equal-weight score and 5423 without hydrophobicity; pH 2.2 FAIL, pH 7 rank 1.
- **Measured HMF uptake:** 291 to 399 mg/g at the feed's HMF concentration, [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017). From its own paper, at that paper's pH, temperature and dose; not measured in this feed and not directly comparable with other papers.
- **Calculated:** opening 3.41 A, largest cavity 11.46 A, no channel wide enough for HMF in the rigid crystal; geometric packing 173 mg/g; 0.00 mmol/g aromatic faces, 0.00 hydrogen-bond donors, 0.00 acceptors within reach; hydrophobicity 5.91 with PACMAN's and 5.94 with EQeq's charges.
- **Stability in water:** pH 2.2: published breakdown, for the exact MOF (test: pH 4.5; read: full text). Fully decomposed in under one hour at pH 4.5; the feed is more acidic. pH 7: published evidence disagrees, for the exact MOF (test: pH 6.5; read: full text). About 40% of the crystalline phase lost within 2 h at pH 6.5, then no further loss to 24 h. The medium was phosphate-buffered, and phosphate itself attacks ZIF-8, so the loss in a phosphate-free stream may differ. Main source: [10.1021/acsomega.5c13152](https://doi.org/10.1021/acsomega.5c13152).
- **HMF against levulinic acid:** fit ratio 0.68 (shape only).
- **Binding:** UNVALIDATED BINDING ESTIMATE, HMF -68, levulinic acid -69, water -26 kJ/mol. The differences say nothing about selectivity, because better places may have been missed.
- **Warnings:** none raised.
- **How steady is its place?** In the first ten in 0.0% of 5,000 random weightings (ranks 15 to 5801); with EQeq's charges it moves down by 47 places.

### 2. NU-1000

- **Source:** benchmark_cif, `NU-1000_as_measured.cif`; 2 source files; identifier Sde1248e48e43794; formula C44H30O16Zr3.
- **Made?** made. The crystal structure was reported in 10.1039/c8ce00455b: coremof2024/SI/CR/ASR/2019[Zr][csq]3[ASR]1.cif, a file of that paper, has the same lattice number for number and the same metals and the same framework.
- **Place:** rank 2 by measured HMF uptake; unweighted tier 7; rank 957 by the equal-weight score and 464 without hydrophobicity; pH 2.2 rank 1, pH 7 rank 2.
- **Measured HMF uptake:** 181 to 244 mg/g at the feed's HMF concentration, [10.1039/c6cc05864g](https://doi.org/10.1039/c6cc05864g). From its own paper, at that paper's pH, temperature and dose; not measured in this feed and not directly comparable with other papers.
- **Calculated:** opening 28.32 A, largest cavity 29.20 A, channels along a, b, c; geometric packing 743 mg/g; 5.36 mmol/g aromatic faces, 2.76 hydrogen-bond donors, 1.84 acceptors within reach; hydrophobicity 3.31 with PACMAN's and 5.56 with EQeq's charges.
- **Stability in water:** pH 2.2: published evidence that it survives, for the exact MOF (test: stomach acid; read: abstract). Called acid-stable; it protects insulin in stomach acid. A second study says the same (10.1021/acsami.2c18452, abstract). Neither abstract gives the pH or the time. pH 7: published evidence that it survives, for the exact MOF (test: water; read: abstract). Stable to linker hydrolysis in water but collapses when activated from water; exchange to a low-capillary-force solvent such as acetone avoids it. Main source: [10.1021/jacs.8b02089](https://doi.org/10.1021/jacs.8b02089), [10.1039/c4cc02401j](https://doi.org/10.1039/c4cc02401j).
- **HMF against levulinic acid:** fit ratio 0.99 (shape only).
- **Binding:** UNVALIDATED BINDING ESTIMATE, HMF -117, levulinic acid -187, water -88 kJ/mol. The differences say nothing about selectivity, because better places may have been missed. More than adsorption: levulinic acid: proton shared between the molecule's H and the framework's O, 1.35 A.
- **Warnings:** Zr node with 2.7 of 4 carboxylate oxygens per metal: its other sites may bind levulinic or formic acid instead of HMF.
- **How steady is its place?** In the first ten in 0.0% of 5,000 random weightings (ranks 221 to 5551); with EQeq's charges it moves up by 592 places.

### 3. CAU-23(Al)

- **Source:** litmof_db_ccdc, `ZOVHUQ.cif`; 1 source file; identifier S000b538d7005769; formula C6H3AlO5S.
- **Made?** made. The framework was made and its HMF uptake measured in 10.1021/acsami.6c13523. The file itself: Named after CSD refcode ZOVHUQ. The paper was not identified here, and an entry in a database alone is not taken as proof of synthesis.
- **Place:** rank 3 by measured HMF uptake; unweighted tier 10; rank 1483 by the equal-weight score and 2498 without hydrophobicity; pH 2.2 rank 2, pH 7 rank 3.
- **Measured HMF uptake:** 201 to 205 mg/g at the feed's HMF concentration, [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523). From its own paper, at that paper's pH, temperature and dose; not measured in this feed and not directly comparable with other papers.
- **Calculated:** opening 6.06 A, largest cavity 7.09 A, channels along b; geometric packing 156 mg/g; 3.50 mmol/g aromatic faces, 3.50 hydrogen-bond donors, 0.00 acceptors within reach; hydrophobicity 4.35 with PACMAN's and 4.71 with EQeq's charges.
- **Stability in water:** pH 2.2: published evidence disagrees, for the same framework family (test: pH 1; read: full text). No acid test retrieved. MIL-53(Al)-TDC, the same metal and linker in another framework, partly decomposes at pH 1. pH 7: published evidence that it survives, for the exact MOF (test: water and water vapour; read: full text). 5000 cycles in water vapour between 20 and 120 C left its crystals and its water uptake unchanged. Preliminary tests in water at room temperature and above did not harm it either. Main source: [10.1039/c8ta04407d](https://doi.org/10.1039/c8ta04407d), [10.1038/s41467-019-10960-0](https://doi.org/10.1038/s41467-019-10960-0).
- **HMF against levulinic acid:** fit ratio 0.73 (shape only).
- **Binding:** UNVALIDATED BINDING ESTIMATE, HMF -120, levulinic acid -124, water -53 kJ/mol. The differences say nothing about selectivity, because better places may have been missed.
- **Warnings:** none raised.
- **How steady is its place?** In the first ten in 0.0% of 5,000 random weightings (ranks 1141 to 3728); with EQeq's charges it moves down by 871 places.

### 4. MIL-53(Al)-FA

- **Source:** CSD-modified, `2015[Al][bpq]3[ASR]1.cif`; 5 source files; identifier Sea43c31b7651972; formula C4H3AlO5.
- **Made?** made. The crystal structure was reported in 10.1002/anie.201410459; its collection's table names the paper.
- **Place:** rank 4 by measured HMF uptake; unweighted tier 39; rank 6676 by the equal-weight score and 8786 without hydrophobicity; pH 2.2 rank 3, pH 7 rank 4.
- **Measured HMF uptake:** 122 to 125 mg/g at the feed's HMF concentration, [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523). From its own paper, at that paper's pH, temperature and dose; not measured in this feed and not directly comparable with other papers.
- **Calculated:** opening 5.36 A, largest cavity 5.82 A, channels along a; geometric packing 37 mg/g; 0.00 mmol/g aromatic faces, 0.00 hydrogen-bond donors, 0.00 acceptors within reach; hydrophobicity 4.51 with PACMAN's and 5.44 with EQeq's charges.
- **Stability in water:** pH 2.2: unknown. No test of this framework that covers pH 2.2 was found. Its class, aluminium carboxylates, counts as contested (10.1039/c8ta04407d), which is a pointer and no evidence for this one. Tested members disagree in acid. MIL-53(Al)-TDC partly decomposes within 24 h at pH 1 (10.1039/c8ta04407d) and NH2-MIL-101(Al) is last of nine in acid and base (10.1016/j.micromeso.2015.11.055, search summary); DUT-5 is stable from pH 2 to 11 (10.1039/c7nr06019j, abstract) and MIL-53(Al) in acidic water (10.1016/j.ijhydene.2013.07.054, search summary). In water vapour most are stable over many cycles, but MIL-110(Al) is not (10.3390/nano12122092, abstract). pH 7: published evidence that it survives, for the exact MOF (test: water vapour; read: abstract). Hydrothermal stability called proven. Main source: [10.1039/c8dt04688c](https://doi.org/10.1039/c8dt04688c).
- **HMF against levulinic acid:** fit ratio 0.50 (shape only).
- **Binding:** UNVALIDATED BINDING ESTIMATE, HMF -129, levulinic acid -126, water -48 kJ/mol. The differences say nothing about selectivity, because better places may have been missed.
- **Warnings:** none raised.
- **How steady is its place?** In the first ten in 0.0% of 5,000 random weightings (ranks 2827 to 8779); with EQeq's charges it moves down by 697 places.

### 5. ZIF-90

- **Source:** litmof_db_ccdc, `YESYON.cif`; 1 source file; identifier S140f27dadff6893; formula C8H6N4O2Zn.
- **Made?** made. The crystal structure was reported in 10.1021/jacs.7b10897; the Crystallography Open Database's entry 4126891 has the same cell, metals, and carbon and nitrogen per metal.
- **Place:** rank 5 by measured HMF uptake; unweighted tier 20; rank 4176 by the equal-weight score and 6829 without hydrophobicity; pH 2.2 FAIL, pH 7 rank 5.
- **Measured HMF uptake:** 46 mg/g at the feed's HMF concentration, [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017). From its own paper, at that paper's pH, temperature and dose; not measured in this feed and not directly comparable with other papers.
- **Calculated:** opening 3.13 A, largest cavity 10.77 A, no channel wide enough for HMF in the rigid crystal; geometric packing 103 mg/g; 0.00 mmol/g aromatic faces, 0.00 hydrogen-bond donors, 0.00 acceptors within reach; hydrophobicity 5.14 with PACMAN's and 5.69 with EQeq's charges.
- **Stability in water:** pH 2.2: published breakdown, for a related metal-linker class (read: full text). Azolate frameworks usually resist base but not acid, because protons bind azolates strongly. ZIF-8 is the tested member (10.1021/acsomega.5c13152). pH 7: published evidence that it survives, for the exact MOF (test: water; read: full text). Diffraction pattern kept after one uptake and regeneration in water, pH not stated. ZIF-8 lost about 40% in phosphate buffer at pH 6.5. Main source: [10.1039/c9sc03916c](https://doi.org/10.1039/c9sc03916c), [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017).
- **HMF against levulinic acid:** fit ratio 0.72 (shape only).
- **Binding:** UNVALIDATED BINDING ESTIMATE, HMF -106, levulinic acid -108, water -55 kJ/mol. The differences say nothing about selectivity, because better places may have been missed.
- **Warnings:** none raised.
- **How steady is its place?** In the first ten in 0.0% of 5,000 random weightings (ranks 1079 to 6875); with EQeq's charges it moves down by 157 places.

### 6. ERARUM

- **Source:** CSD_MOF_Collection-2, `erarum_P1_H.cif`; 2 source files; identifier S0d15c4153b0bcac; formula C78H48O16Zr3.
- **Made?** made. The crystal structure was reported in 10.1021/jacs.6b03689; the Crystallography Open Database's entry 4130457 has the same cell, metals, and carbon and nitrogen per metal.
- **Place:** rank 6 by unweighted tier; unweighted tier 1; rank 1 by the equal-weight score and 24 without hydrophobicity; pH 2.2 rank 4, pH 7 rank 6.
- **Calculated:** opening 11.11 A, largest cavity 20.73 A, channels along a, b, c; geometric packing 1,129 mg/g; 15.84 mmol/g aromatic faces, 0.00 hydrogen-bond donors, 0.00 acceptors within reach; hydrophobicity 5.52 with PACMAN's and 5.61 with EQeq's charges.
- **Stability in water:** pH 2.2: unknown. No test of this framework that covers pH 2.2 was found. Its class, high valent carboxylates, counts as supported (10.1002/adma.201704303), which is a pointer and no evidence for this one. Zirconium, hafnium, titanium, chromium(III) and iron(III). In acid, a nine-framework comparison puts MIL-101(Cr) and the UiO-66 family first (10.1016/j.micromeso.2015.11.055, search summary). Near neutral pH, UiO-66 decomposes in buffers, and linker topicity rather than node connectivity is reported to govern stability in water (10.1039/d4qi01366b). Iron(III) members disagree near neutral pH: MIL-100(Fe) and MIL-53(Fe) collapse at pH 7 and room temperature (10.1016/j.micromeso.2015.07.037, abstract), while PCN-600 and Fe-HAF-1 are reported as stable there. pH 7: unknown. No test of this framework that covers pH 7 was found. Its class, high valent carboxylates, counts as supported (10.1002/adma.201704303), which is a pointer and no evidence for this one. Zirconium, hafnium, titanium, chromium(III) and iron(III). In acid, a nine-framework comparison puts MIL-101(Cr) and the UiO-66 family first (10.1016/j.micromeso.2015.11.055, search summary). Near neutral pH, UiO-66 decomposes in buffers, and linker topicity rather than node connectivity is reported to govern stability in water (10.1039/d4qi01366b). Iron(III) members disagree near neutral pH: MIL-100(Fe) and MIL-53(Fe) collapse at pH 7 and room temperature (10.1016/j.micromeso.2015.07.037, abstract), while PCN-600 and Fe-HAF-1 are reported as stable there.
- **HMF against levulinic acid:** fit ratio 0.94 (shape only).
- **Binding:** UNVALIDATED BINDING ESTIMATE, HMF -72, levulinic acid -101, water -49 kJ/mol. The differences say nothing about selectivity, because better places may have been missed.
- **Warnings:** the file lacks hydrogens on its metal node.
- **How steady is its place?** In the first ten in 95.8% of 5,000 random weightings (ranks 1 to 268); with EQeq's charges it moves down by 34 places.

### 7. ADATEG

- **Source:** CSD-modified, `2012[Cu][nts]3[ASR]2.cif`; 1 source file; identifier Sebd15936218189f; formula C84H45Cu3NO12.
- **Made?** made. The crystal structure was reported in 10.1002/anie.201201202; its collection's table names the paper.
- **Place:** rank 7 by unweighted tier; unweighted tier 1; rank 2 by the equal-weight score and 8 without hydrophobicity; pH 2.2 FAIL, pH 7 rank 7.
- **Calculated:** opening 13.34 A, largest cavity 27.34 A, channels along a, b, c; geometric packing 1,814 mg/g; 15.59 mmol/g aromatic faces, 0.00 hydrogen-bond donors, 8.27 acceptors within reach; hydrophobicity 5.38 with PACMAN's and 5.47 with EQeq's charges.
- **Stability in water:** pH 2.2: published breakdown, for a related metal-linker class (read: full text). pH 7: unknown. Class evidence, not a test of this framework. MOF-5(Zn) and HKUST-1(Cu) are classed as water sensitive (10.1021/acs.chemrev.9b00746, full text); most Cu-O frameworks are described as prone to hydrolysis and Zn-MOF-74 as water sensitive (10.1039/d3sc06076d, full text); HKUST-1 is second-last of nine in acid and base (10.1016/j.micromeso.2015.11.055). Exceptions are published, so an individual framework may be excluded wrongly. Main source: [10.1039/d3sc06076d](https://doi.org/10.1039/d3sc06076d).
- **HMF against levulinic acid:** fit ratio 0.99 (shape only).
- **Binding:** not estimated: 1,160 atoms in the cell that keeps a molecule away from its images, more than the 1,000 this computer's memory takes.
- **Warnings:** bare, Lewis-acidic Cu sites; they may bind levulinic or formic acid instead of HMF and carry water in use; coordinated water or solvent seems to be missing: 23 Cu have an empty site, and dataset/CSD-modified/cifs/NCR/ADATEG_FSR_pacman.cif has more ligands on its metals (FAIL at check B). Hydrophobicity and rank are unreliable; accessible tertiary amine groups may attract levulinic and formic acid; no second source confirms that the file holds the whole crystal; if a net or a cluster is missing from it, the pores are narrower than calculated.
- **How steady is its place?** In the first ten in 90.4% of 5,000 random weightings (ranks 1 to 499); with EQeq's charges it moves down by 229 places.

### 8. BUT-33

- **Source:** litmof_db_ccdc, `LUVNUO.cif`; 3 source files; identifier Sbdb2ea5bb1f60ed; formula C20H12N6Ni.
- **Made?** made. The crystal structure was reported in 10.1021/jacs.0c05074: coremof2024/SI/NCR/both/ja0c05074_si_003_ASR_pacman.cif, a file of that paper, has the same lattice number for number and the same metals, and as much carbon and nitrogen per metal.
- **Place:** rank 8 by unweighted tier; unweighted tier 1; rank 3 by the equal-weight score and 37 without hydrophobicity; pH 2.2 rank 5, pH 7 rank 8.
- **Calculated:** opening 18.13 A, largest cavity 26.28 A, channels along a, b, c; geometric packing 1,250 mg/g; 13.71 mmol/g aromatic faces, 0.00 hydrogen-bond donors, 0.00 acceptors within reach; hydrophobicity 5.41 with PACMAN's and 1.35 with EQeq's charges.
- **Stability in water:** pH 2.2: unknown. No test of this framework that covers pH 2.2 was found; its paper reports one in 4 M NaOH (10.1021/jacs.0c05074). The rule for azolates rests on ZIF-8, a zinc imidazolate. Ni3(BTP)2, a nickel pyrazolate, survives two weeks in boiling water from pH 2 to 14 (10.1039/c1sc00136a, abstract), so that rule is not applied to nickel pyrazolates. One tested member does not show that the others survive. pH 7: published evidence that it survives, for the exact MOF (test: 4 M NaOH; read: abstract). BUT-33, a nickel pyrazolate. The abstract names only 4 M NaOH. That it survives neutral water as well is inferred from that. Acid was not tested. Main source: [10.1021/jacs.0c05074](https://doi.org/10.1021/jacs.0c05074).
- **HMF against levulinic acid:** fit ratio 0.91 (shape only).
- **Binding:** UNVALIDATED BINDING ESTIMATE, HMF -70, levulinic acid -85, water -25 kJ/mol. The differences say nothing about selectivity, because better places may have been missed.
- **Warnings:** bare, Lewis-acidic Ni sites; they may bind levulinic or formic acid instead of HMF and carry water in use; toxic metal: Ni (class 2A, toxic depending on the route) in ICH Q3D(R2).
- **How steady is its place?** In the first ten in 85.4% of 5,000 random weightings (ranks 2 to 445); with EQeq's charges it moves down by 1,239 places.

### 9. NU-1100

- **Source:** CSD_MOF_Collection-2, `bolzin_P1.cif`; 2 source files; identifier S7ee510152453dfc; formula C78H33O16Zr3.
- **Made?** made. The crystal structure was reported in 10.1002/chem.201402895; refcode BOLZIN was looked up by hand: zirconium, the pyrene linker with four ethynylbenzoate arms and three linkers to a node are those of NU-1100 in the records of that paper; its cell was not compared.
- **Place:** rank 9 by unweighted tier; unweighted tier 1; rank 4 by the equal-weight score and 66 without hydrophobicity; pH 2.2 rank 6, pH 7 rank 9.
- **Calculated:** opening 7.76 A, largest cavity 18.71 A, channels along a, b, c; geometric packing 746 mg/g; 16.00 mmol/g aromatic faces, 0.00 hydrogen-bond donors, 0.00 acceptors within reach; hydrophobicity 5.47 with PACMAN's and 5.67 with EQeq's charges.
- **Stability in water:** pH 2.2: unknown. No test of this framework that covers pH 2.2 was found. Its class, high valent carboxylates, counts as supported (10.1002/adma.201704303), which is a pointer and no evidence for this one. Zirconium, hafnium, titanium, chromium(III) and iron(III). In acid, a nine-framework comparison puts MIL-101(Cr) and the UiO-66 family first (10.1016/j.micromeso.2015.11.055, search summary). Near neutral pH, UiO-66 decomposes in buffers, and linker topicity rather than node connectivity is reported to govern stability in water (10.1039/d4qi01366b). Iron(III) members disagree near neutral pH: MIL-100(Fe) and MIL-53(Fe) collapse at pH 7 and room temperature (10.1016/j.micromeso.2015.07.037, abstract), while PCN-600 and Fe-HAF-1 are reported as stable there. pH 7: published evidence that it survives, for the exact MOF (test: water; read: abstract). Called water-stable in the title of its paper. The abstract names no test and no pH. Main source: [10.1002/chem.201402895](https://doi.org/10.1002/chem.201402895).
- **HMF against levulinic acid:** fit ratio 0.94 (shape only).
- **Binding:** not estimated: 1,040 atoms in the cell that keeps a molecule away from its images, more than the 1,000 this computer's memory takes.
- **Warnings:** no second source confirms that the file holds the whole crystal; if a net or a cluster is missing from it, the pores are narrower than calculated; the file lacks hydrogens on its metal node.
- **How steady is its place?** In the first ten in 77.2% of 5,000 random weightings (ranks 2 to 358); with EQeq's charges it moves down by 12 places.

### 10. UTSA-98

- **Source:** CSD-modified, `2021[Cu][lvt]3[ASR]1.cif`; 2 source files; identifier Sea41fec6572f1fb; formula C23H13CuO4.
- **Made?** made. The crystal structure was reported in 10.1021/acs.inorgchem.1c02552; its collection's table names the paper.
- **Place:** rank 10 by unweighted tier; unweighted tier 1; rank 5 by the equal-weight score and 16 without hydrophobicity; pH 2.2 FAIL, pH 7 rank 10.
- **Calculated:** opening 10.19 A, largest cavity 15.03 A, channels along a, b, c; geometric packing 1,191 mg/g; 16.79 mmol/g aromatic faces, 0.00 hydrogen-bond donors, 9.59 acceptors within reach; hydrophobicity 5.34 with PACMAN's and 4.74 with EQeq's charges.
- **Stability in water:** pH 2.2: published breakdown, for a related metal-linker class (read: full text). pH 7: unknown. Class evidence, not a test of this framework. MOF-5(Zn) and HKUST-1(Cu) are classed as water sensitive (10.1021/acs.chemrev.9b00746, full text); most Cu-O frameworks are described as prone to hydrolysis and Zn-MOF-74 as water sensitive (10.1039/d3sc06076d, full text); HKUST-1 is second-last of nine in acid and base (10.1016/j.micromeso.2015.11.055). Exceptions are published, so an individual framework may be excluded wrongly. Main source: [10.1039/d3sc06076d](https://doi.org/10.1039/d3sc06076d).
- **HMF against levulinic acid:** fit ratio 0.98 (shape only).
- **Binding:** UNVALIDATED BINDING ESTIMATE, HMF -61, levulinic acid -64, water -39 kJ/mol. The differences say nothing about selectivity, because better places may have been missed. More than adsorption: water: O bound to Cu, 2.39 A.
- **Warnings:** bare, Lewis-acidic Cu sites; they may bind levulinic or formic acid instead of HMF and carry water in use; coordinated water or solvent seems to be missing: 4 Cu have an empty site, and dataset/litmof_db_ccdc/FSR/neutral/GATMOH.cif has more ligands on its metals (REVIEW at check B). Hydrophobicity and rank are unreliable.
- **How steady is its place?** In the first ten in 79.7% of 5,000 random weightings (ranks 2 to 571); with EQeq's charges it moves down by 713 places.

### How the order is made

Frameworks with a measured HMF uptake come first, by that uptake (5 here). The others follow by unweighted tiers over packed room, aromatic faces, hydrogen-bonding sites and hydrophobicity: tier 1 holds those that no other framework matches or beats on all four. Inside a tier the equal-weight score settles the listing. Frameworks that HMF fits into only if atoms overlap by up to 0.4 A (2094 here) come last, because their rigid crystal has no room for it. Hydrophobicity's benefit is contested, so a ranking without it stands beside the score.

## Frameworks with a measured HMF uptake

Nothing was put in the place of a framework without a matching crystal file. An uptake is used for the order only where its paper supports it; `ranking.csv` says why not otherwise.

| framework | measured HMF uptake at 5 g/L (mg/g) | paper | crystal file | how it was identified, or why there is none | status | rank |
|---|---|---|---|---|---|---|
| NU-1000 | 181 to 244 | [10.1039/c6cc05864g](https://doi.org/10.1039/c6cc05864g) | benchmark_cif: NU-1000_as_measured.cif, 16 structures | listed under this name in config/stability.yaml or config/benchmark.yaml, with its database entry | PASS | 2, by measured HMF uptake |
| ZIF-8 | 291 to 399 | [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017) | coremof2024: 2011[Zn][sod]3[ASR]3.cif, 48 structures | listed under this name in config/stability.yaml or config/benchmark.yaml, with its database entry | PASS | 1, by measured HMF uptake |
| ZIF-90 | 46 | [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017) | litmof_db_ccdc: YESYON.cif, 5 structures | zinc with imidazole-2-carbaldehyde and ZIF-8's sodalite net, as in 10.1021/ja805222x; cell within 0.2% of the crystal of that paper (COD 4108377), which lays two orientations of each aldehyde over each other and cannot be assessed | PASS | 5, by measured HMF uptake |
| ZIF-93 | 73 to 98 | [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017) | none | no zinc 4-methylimidazole-5-carbaldehyde with this net among the supplied files, none in the Crystallography Open Database by composition or by its paper | none | none |
| MIL-53(Al)-TDC | 270 to 275 | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) | none | the supplied aluminium thiophenedicarboxylates all have CAU-23's chains, not MIL-53's. None of the 34 entries of aluminium with sulfur, carbon and oxygen in the Crystallography Open Database is such a framework | none | none |
| UiO-67-2AS(10) | 837 | [10.1021/acssuschemeng.4c09346](https://doi.org/10.1021/acssuschemeng.4c09346) | none | UiO-67 grafted with an aminosilane (10.1021/acssuschemeng.4c09346); no crystal file describes the grafted material, and the bare parent is another adsorbent | none | none |
| MOF-808 | none at the feed's concentration | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) | CSD_MOF_Collection-2: dushil_P1_H.cif, 2 structures | Zr6 nodes that six trimesates join, two trimesates and six formates to a node, and the same net as the crystal of 10.1021/ja500330a, whose disordered formates keep it from being assessed | PASS | 1153, by unweighted tier |
| UiO-66 | none at the feed's concentration | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) | coremof2024: 2015[Zr][fcu]3[ASR]1.cif, 11 structures | listed under this name in config/stability.yaml or config/benchmark.yaml, with its database entry | PASS | 4833, by unweighted tier |
| HKUST-1 | none at the feed's concentration | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) | litmof_db_ccdc: UVIPIZ.cif, 58 structures | listed under this name in config/stability.yaml or config/benchmark.yaml, with its database entry | PASS | 4030, by unweighted tier |
| MIL-100(Al) | none at the feed's concentration | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) | coremof2024: cm901983a_si_001_ASR_pacman.cif, 2 structures | supporting information of the paper that reports it, 10.1021/cm901983a; also open as COD 4001058 (cubic, 71.69 A) | PASS | 43, by unweighted tier |
| CAU-23(Al) | 201 to 205 | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) | litmof_db_ccdc: ZOVHUQ.cif, 3 structures | aluminium hydroxide chains with thiophene-2,5-dicarboxylate, half of the aluminium atoms with their two hydroxides side by side and half with them opposite, as described in 10.1038/s41467-019-10960-0 | PASS | 3, by measured HMF uptake |
| MIL-53(Al)-FA | 122 to 125 | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) | CSD-modified: 2015[Al][bpq]3[ASR]1.cif, 1 structure | aluminium fumarate with MIL-53's chains and net, from its structure paper 10.1002/anie.201410459 | PASS | 4, by measured HMF uptake |
| MIL-53(Al)-NDC | 203 to 208 | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) | none | the paper's supplement does not say which naphthalenedicarboxylate it used. The supplied files hold the 1,4 compound (WOJJOV) and a closed form of the 2,6 compound (PARPII), and the Crystallography Open Database has the 1,4 compound (4108452); choosing one would be a guess | none | none |
| MIL-53(Al)-BPDC | 129 to 132 | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) | none | no aluminium biphenyldicarboxylate with MIL-53's chains among the supplied files or in the Crystallography Open Database; those that hold this linker are MOF-520 | none | none |
| MAF-5 | none at the feed's concentration | [10.1021/acs.iecr.0c01415](https://doi.org/10.1021/acs.iecr.0c01415) | litmof_db_ccdc: MECWIB.cif, 2 structures | zinc 2-ethylimidazolate with the net of the zeolite analcime (ANA), as in 10.1002/anie.200503778 | PASS | 1190, by unweighted tier |
| MAF-6 | none at the feed's concentration | [10.1021/acs.iecr.0c01415](https://doi.org/10.1021/acs.iecr.0c01415) | litmof_db_ccdc: IGOGOD.cif, 2 structures | zinc 2-ethylimidazolate with the net of the zeolite RHO, as in 10.1002/anie.200503778 | PASS | 69, by unweighted tier |

The packed room is a lower limit and no capacity: rigid molecules placed at random leave gaps, and a rigid crystal cannot widen. 3 of the 5 frameworks ranked by their uptake take up more than it holds: ZIF-8 (291 to 399 mg/g against 173), CAU-23(Al) (201 to 205 mg/g against 156), MIL-53(Al)-FA (122 to 125 mg/g against 37).

## Comparison with experiment

Measured: how much more HMF than levulinic acid a powder takes up from a mixture, per unit of starting concentration. Calculated: how much more often a random placement of HMF fits than one of levulinic acid. The second knows only shape. Agreement would not prove it right, and nothing was adjusted to improve it.

| framework | measured selectivity | source | conditions | calculated fit ratio | binding, HMF minus levulinic acid (kJ/mol) | structure used | result |
|---|---|---|---|---|---|---|---|
| UiO-66 | 0.923 | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) | 30 C, 2 h, pH not stated; with formic acid, fructose, levulinic acid | 0.29 ± 0.02 | none | coremof2024: data/coremof2024/SI/CR/ASR/2015[Zr][fcu]3[ASR]1.cif | they disagree |
| HKUST-1 | 4.200 | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) | 30 C, 2 h, pH not stated; with levulinic acid | 0.78 ± 0.06 | none | litmof_db_ccdc: dataset/litmof_db_ccdc/FSR/neutral/UVIPIZ.cif | they disagree |
| MIL-100(Al) | 1.182 | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) | 30 C, 2 h, pH not stated; with formic acid, fructose, levulinic acid | 0.96 ± 0.08 | none | coremof2024: data/coremof2024/SI/NCR/Chen_Manz/cm901983a_si_001_ASR_pacman.cif | they disagree |
| MOF-808 | 0.017 | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) | 30 C, 2 h, pH not stated; with formic acid, fructose, levulinic acid | 0.96 ± 0.08 | none | CSD_MOF_Collection-2: dataset/CSD_MOF_Collection-2/dushil_P1_H.cif | they disagree |

The mixtures were 20 g/L HMF with 5 g/L of each other solute at 30 C for 2 h. The screening feed has 5 g/L HMF beside 20 g/L levulinic acid at 25 C, so none of these values is directly comparable with it. The selectivities were worked out from printed uptakes and starting concentrations (supporting information only), except where the paper prints them.

### Where four known frameworks land

| framework | structures | status | pH 2.2 | pH 7 | rank | tier | why, and warnings |
|---|---|---|---|---|---|---|---|
| NU-1000 | 16 | PASS | PASS | PASS | 2 | 7 | Zr node with 2.7 of 4 carboxylate oxygens per metal: its other sites may bind levulinic or formic acid instead of HMF |
| UiO-66 | 11 | PASS | PASS | PASS | 4833 | 16 | no warning |
| ZIF-8 | 48 | PASS | FAIL | PASS | 1 | 2 | no warning |
| HKUST-1 | 58 | PASS | FAIL | PASS | 4030 | 14 | no warning |

## How firm is the order?

- **Weights.** Of the first ten by the equal-weight score, the share of 5,000 random weightings that keep each in the first ten: ERARUM 96%, ADATEG 90%, BUT-33 85%, NU-1100 77%, UTSA-98 80%, c6ce00407e7_ASR_pacman 69%, TUDPUH 57%, CAVPUM 54%, MOF-399 60%, BIBXOB 23%.
- **Without hydrophobicity.** In the first ten of the score both with and without it: ADATEG, MOF-399.
- **Other charges.** EQeq's charges give a second hydrophobicity for 11,824 frameworks. The place in the equal-weight ranking moves by 716 at the median and 5,854 at most. Every value is in `ranking.csv`. EQeq (10.1021/jz3008485) is computed with converged sums, because the package's own sums depend on where the file puts the origin of the cell. It has no charges for 394 frameworks: 247 with an element that is not in its table; 146 for which its equations fail; 1 too large for the memory.
- **Water on the metals.** 2,026 frameworks stand in the order with the water on their metals and pass as a dried file as well. If the dried files stood for them, 44 of them would be among the first 100, against 14 now. With their water those 44 have ranks from 2 to 1,503, 285 at the median. 44 of them have less room than when dried, and 43 attract water more strongly. In the classical model a bare metal draws water less than the same metal with a water molecule on it, although the crystals show that water sits there. 31 of the first 100 frameworks, and 226 of the first 1,000, stand in it as files that lost such water (`stripped_water`), because no complete file of them passes with as few doubts. **They probably stand too high.** `validation/water_on_the_metals.csv` lists every pair.
- **Frameworks that stay near the top whatever is chosen** (tiers, equal weights, without hydrophobicity, EQeq's charges, random weights): 0 in the first 10; 0 in the first 25; 0 in the first 50; 0 in the first 100; 0 in the first 250; 6 in the first 500 (ERARUM, ADATEG, NU-1100, HAFTOZ, ja9b13072_si_002_3_ASR_pacman, am9b14439_si_002_ASR_pacman); 47 in the first 1,000. For the first 10 places nine of ten random weightings count, for the others all of them. The column `stays_near_the_top` in `ranking.csv` marks them.

## Feed and molecules

|  | pH 2.2, as received | pH 7, neutralised |
|---|---|---|
| pH | 2.209 | 7.02 |
| levulinic acid present as levulinate | 0.4% | 99.6% |
| formic acid present as formate | 2.8% | 99.9% |
| strong base needed (mol/L) | none | 0.37 |

Both contain 5.021 g/L HMF, 20.251 g/L levulinic acid, 9.103 g/L formic acid and 9.854 g/L glucose at 298 K ([10.1021/acsomega.1c01894](https://doi.org/10.1021/acsomega.1c01894)). The settings of each case are in `operating_pH_2.2.yaml` and `operating_pH_7.yaml`.

| molecule | PubChem | InChIKey | PubChem, 3D record and SMILES agree |
|---|---|---|---|
| HMF | 237332 | NOEGNKMFWQHSLB-UHFFFAOYSA-N | yes |
| levulinic acid | 11579 | JOOXCMJARBKPKM-UHFFFAOYSA-N | yes |
| formic acid | 284 | BDAGIHXWWSANSR-UHFFFAOYSA-N | yes |
| water | 962 | XLYOFNOQVPJJNP-UHFFFAOYSA-N | yes |

## Do the databases reproduce?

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

## Heavy calculations

Every energy here is an UNVALIDATED BINDING ESTIMATE. It stands beside the ranking and never changes it.

- **Binding estimate.** One method for HMF, levulinic acid and water. A classical model finds places for the molecule in the rigid, dry framework; the machine-learned potential UMA picks the best of them and relaxes the molecule there. The framework's hydrogens are first moved to the bond lengths that neutron diffraction finds (10.1107/S0108768110012048), because X-rays place them about 0.14 A too close to their atoms, which misleads UMA. The energy is that of framework and molecule together minus that of the same atoms with every link between the two cut. It leaves out solvent, strain of the molecule and temperature. For these three molecules in ZIF-8 and UiO-66 this recipe came within its set limit of DFT energies corrected for basis-set overlap. UMA fails its test against measured isotherms: with such hydrogens it comes within the limit for NU-1000 but misses ZIF-8's by far, and both have to be met. So it does not predict uptake.
- **More than adsorption.** A relaxed molecule that ends up bound to a framework atom, or shares a proton with it, is marked as such in the tables: its energy is that of a reaction with a dry framework, not of adsorption from water. Bound means closer than 1.25 times the sum of the covalent radii, shared means a hydrogen within 1.5 A; both limits are judgement calls.
- **DFT check.** PBE-D3(BJ) with counterpoise correction at the same geometry, where the framework is small and has no open-shell metal.
- **UMA against DFT.** In 15 energies of 5 ranked frameworks UMA is off by 8.0 kJ/mol (root mean square), 16.7 at most. The limit it was held to in ZIF-8 and UiO-66 is 5.7, so the agreement found there does not hold in general. The lead of HMF over levulinic acid is off by 6.0 kJ/mol in 5 frameworks at the same places; which places are found matters more.
- **Starting places.** The queue relaxes only the best of twenty places that the classical model proposes, and that can miss a much better one. In two of the frameworks where HMF and levulinic acid differ most, the weaker molecule was started again from the hydrogen bond that the other had found (`dev/start_test.py`). It gained 20 and 29 kJ/mol: in 437-MOF HMF's lead fell from 27 to 8 kJ/mol, and in ERARUM levulinic acid's lead of 29 vanished. An energy here can therefore be too weak by as much, and the difference between two molecules says nothing about selectivity.
- **Incomplete files.** 7 of the 38 frameworks with an estimate carry the warning `charge` (rank 6, 12, 15, 21, 23, 41, 45): hydrogens or ions are missing from the file, or it cannot be told whether they are. UMA is then given a framework that does not exist in that form. A bare oxygen on a metal node can hold an acid too strongly.
- **Order.** The queue follows the overall order (`rank` in `ranking.csv`), in which a framework counts that passes at either pH. `rank_pH_2.2` and `rank_pH_7` stand beside it, and `operating_case` in the queue's table names the feeds that a line is for. One calculation serves both feeds, because the molecules are neutral in it; levulinate at pH 7 has its own lines. A framework is finished before the next one starts. A stopped queue goes on with the first missing job; a failed job is recorded with its reason and the queue goes on.

- Ranked frameworks: 12,228. Jobs: 73,368, of which 126 completed, 0 failed, 35,708 not applicable to their framework, 37,534 queued. The table has 12,225 more lines for levulinate at pH 7, which no method here can treat.
- Too large for a binding estimate on this computer (more than 1,000 atoms): 2 of the first 10, 4 of the first 25, 16 of the first 100, 673 of all 12,228 ranked frameworks.
- Highest rank with every job finished: 44. Highest rank with all three binding estimates: 44.
- Next: rank 45, S350300fe8817135, bind water.
- The queue stopped because the time set for it (6 h) was used up.
- Machine: 10 processor cores, 24.0 GiB of memory and 20.7 GiB of free disk; CP2K found, UMA found; load 4.1 when the queue began.
- GCMC and MD are not in the queue, because a model has to pass every test against measured isotherms first. The classical model misses the first slope of both measured HMF isotherms (ZIF-8 and NU-1000). With the pores filled, as they were in the experiments, the classical model passes on ZIF-8 and fails on NU-1000, where HMF binds 13 times too strongly.
- At pH 7 levulinic acid is the levulinate ion. A single ion in a periodic cell needs a counterion or a charge correction, and neither UMA's task nor the classical model was tested for ions.

## What can be trusted, and how far

| kind | what |
|---|---|
| calculated directly | pore diameters, surface and volume (Zeo++); whether a rigid HMF fits; contacts within reach; geometric packing; formula and charge balance |
| measured, from papers | HMF uptake and selectivity of the named frameworks, each with its DOI and conditions; most stability evidence |
| supported by literature, not by a test of this framework | stability taken from the metal-linker class; warnings on bare metals, open nodes and amines |
| estimated | water's affinity from a classical model with PACMAN's or EQeq's charges in a rigid dry pore; likely surface charge at pH 7; electrostatic potential |
| not validated | every binding energy; the ranking itself |
| missing | HMF isotherms for nearly all frameworks; simulated uptake and selectivity, because no model has passed every test against measured isotherms; levulinate at pH 7; kinetics and regeneration of untested frameworks |

Little confidence should be placed in the exact order. The checks remove structures that cannot hold HMF or that are known to fall apart; the ranking says which of the remaining ones offer HMF more room and more contacts. It says nothing certain about how much HMF they take up from water beside four times as much levulinic acid.

671 of the ranked frameworks let HMF in only while their metals are bare (`closed_by_water`). With water on the metals, as another crystal of them shows, the opening is too narrow or no room is left. In use the metals take up water again, unless HMF itself takes the site.

1,558 more let HMF in only because something larger was taken off their metals, such as pyridine or dimethylformamide (`closed_as_made`). Another file of the same framework still holds it and is too narrow. Whether these frameworks survive its loss was not looked for.

First experiments worth doing: powder diffraction before and after a day in the real feed at each pH; HMF uptake from water at 5 g/L; then the same with 20 g/L levulinic acid present, because that competitor decides whether the separation works. Read the warnings before making any of them: 168 of the ranked frameworks hold perchlorate, azide, silver acetylide or a linker whose dried frameworks can detonate (`energetic`). Other dangers of making or drying a framework were not looked for.

## Files

`structures/` holds the cleaned CIF, the copy used for calculations and the full record of the first ranked frameworks; `--export ID` writes any other.

`ranking.csv`, `failed.csv`, `review.csv`, `unknown_stability.csv`, `stability_findings.csv` (every published finding used, with its conditions and level), `not_assessed.csv`, `structures.csv` (every structure with every source file), `dataset_manifest.csv`, `dataset_summary.csv`, `heavy_computation_queue.csv`, one folder per collection under `datasets/`. `store.sqlite` holds the cleaned structures, their audit trails and every stage's record with the hash of what it depends on. A `mof_id` is S and the first 15 digits of the SHA-256 of the cleaned CIF that was calculated.
