# Screening of supplied MOF structures for recovering HMF from water (pilot)

The order below is a **recommended experimental testing order**. It is not a prediction of which framework adsorbs best: no calculation here has reproduced a measured isotherm of HMF.

## Summary

|  | count |
|---|---|
| CIF files | 20 |
| distinct file contents | 20 |
| distinct structures | 20 |
| files that repeat a structure | 0 |
| structures found in more than one collection | 0 |
| PASS | 10 |
| FAIL | 6 |
| REVIEW | 3 |
| COULD NOT ASSESS | 1 |
| reached the stability check, stability unknown | 11 |
| made (a paper or database entry reports the crystal) | 14 |
| hypothetical | 1 |
| not established whether made | 5 |
| passing frameworks in the ranking (several structures of one framework count once) | 10 |
| passing frameworks without a rank, because a calculation is missing | 0 |

The overall status is the better of the two operating cases; where they differ, `status_differs_because` in the tables says how.

|  | pH 2.2 (as received) | pH 7 (neutralised) |
|---|---|---|
| PASS | 2 | 10 |
| FAIL | 14 | 6 |
| REVIEW | 3 | 3 |
| COULD NOT ASSESS | 1 | 1 |

### Collections

| collection | CIFs | distinct structures | also elsewhere | PASS | FAIL | REVIEW | COULD NOT ASSESS | ranked | provenance |
|---|---|---|---|---|---|---|---|---|---|
| single entries of the Crystallography Open Database | 1 | 1 | 0 | 1 | 0 | 0 | 0 | 1 | resolved |
| CoRE MOF 2024, public release | 7 | 7 | 0 | 4 | 1 | 1 | 1 | 4 | resolved |
| hMOF, random sample of 20 (validation) | 1 | 1 | 0 | 1 | 0 | 0 | 0 | 1 | resolved |
| CoRE MOF 2024, part derived from the CSD | 4 | 4 | 0 | 2 | 2 | 0 | 0 | 2 | resolved |
| CSD MOF Collection, v601 | 1 | 1 | 0 | 1 | 0 | 0 | 0 | 1 | resolved |
| CSD MOF Collection, v602 | 1 | 1 | 0 | 0 | 0 | 1 | 0 | 0 | resolved |
| undocumented set laid out like CoRE MOF 2024 | 2 | 2 | 0 | 1 | 0 | 1 | 0 | 1 | unresolved |
| LitMOF-DB (CCDC release) | 3 | 3 | 0 | 0 | 3 | 0 | 0 | 0 | resolved |

## What each check did

The checks run from the cheapest to the dearest, and a structure leaves at its first definitive failure. Only these checks can reject.

**pH 2.2**

| check | entering | pass | fail | review | not assessed | skipped |
|---|---|---|---|---|---|---|
| A CIF validity and supported elements | 20 | 20 | 0 | 0 | 0 | 0 |
| B structural validity | 20 | 17 | 2 | 0 | 1 | 0 |
| C formula and charge balance | 17 | 16 | 1 | 0 | 0 | 3 |
| D pore opening | 16 | 10 | 1 | 5 | 0 | 4 |
| E continuous channels | 15 | 10 | 0 | 5 | 0 | 5 |
| F HMF fit | 15 | 13 | 2 | 0 | 0 | 5 |
| G stability in water at the feed's pH | 13 | 5 | 8 | 0 | 0 | 7 |

**pH 7**

| check | entering | pass | fail | review | not assessed | skipped |
|---|---|---|---|---|---|---|
| A CIF validity and supported elements | 20 | 20 | 0 | 0 | 0 | 0 |
| B structural validity | 20 | 17 | 2 | 0 | 1 | 0 |
| C formula and charge balance | 17 | 16 | 1 | 0 | 0 | 3 |
| D pore opening | 16 | 10 | 1 | 5 | 0 | 4 |
| E continuous channels | 15 | 10 | 0 | 5 | 0 | 5 |
| F HMF fit | 15 | 13 | 2 | 0 | 0 | 5 |
| G stability in water at the feed's pH | 13 | 13 | 0 | 0 | 0 | 7 |

- **D** compares Zeo++'s limiting diameter with HMF's narrowest width, 4.14 A. Up to 1 A below goes to review. That margin is a judgement call, not a physical constant.
- **F** makes 100,000 and if needed 1,000,000 random placements of each HMF conformer. Running out is a failure within that budget, not a proof.
- **G** fails a framework only on published breakdown in water at the feed's pH. Unknown stability is not a failure and not a confirmation; see `unknown_stability.csv`.
- Published evidence that a framework opens for molecules of this size turns a failure of the rigid crystal at D, E or F into a pass, marked `flexibility_override`.

## The first ten to test

By the overall order, which takes a framework that passes at either pH:

| rank | framework | metals | opening (A) | room (mg/g) | stability in water, pH 2.2 / pH 7 | warnings |
|---|---|---|---|---|---|---|
| 1 | NU-1000 | Zr | 28.32 | 743 | supported / supported | open node |
| 2 | hMOF-5053197 | Zn | 6.30 | 252 | degrades / unknown | amines, hypothetical |
| 3 | CAVRAU | Zn | 6.43 | 154 | degrades / unknown | none |
| 4 | d4dt01568a2_FSR_pacman | Cu W | 5.26 | 161 | degrades / unknown | charge, structure |
| 5 | cm8b00611_si_005_5_FSR_pacman | Ag | 5.43 | 83 | degrades / unknown | toxic, scarce, low dimensional, charge |
| 6 | d0cc03472j2_4_FSR_pacman | Ag | 5.71 | 45 | degrades / unknown | toxic, scarce, low dimensional, structure |
| 7 | c9dt01677e2_2_FSR_pacman | Cu | 7.62 | 51 | degrades / unknown | bare metal, charge, structure |
| 8 | c8ce01015c2_3_ion_pacman | Gd | 6.30 | 72 | unknown / unknown | charge, structure |
| 9 | WEBKOD | Cd | 4.66 | 0 | degrades / unknown | toxic, scarce, charge |
| 10 | KUDLUR | Dy Cu | 5.01 | 0 | degrades / unknown | bare metal, amines |

Only frameworks that pass at pH 2.2, where the feed is acidic as it comes. This is the list to use if the stream is not neutralised:

| rank | framework | metals | opening (A) | room (mg/g) | stability in water, pH 2.2 / pH 7 | warnings |
|---|---|---|---|---|---|---|
| 1 | NU-1000 | Zr | 28.32 | 743 | supported / supported | open node |
| 2 | c8ce01015c2_3_ion_pacman | Gd | 6.30 | 72 | unknown / unknown | charge, structure |

The first ten of the overall order in detail:

### 1. NU-1000

- **Source:** benchmark_cif, `NU-1000_as_measured.cif`; 1 source file; identifier Sde1248e48e43794; formula C44H30O16Zr3.
- **Made?** made. The framework was made and its HMF uptake measured in 10.1039/c6cc05864g. The file itself: Nothing supplied with the file says whether it was made.
- **Place:** rank 1 by measured HMF uptake; unweighted tier 1; rank 2 by the equal-weight score and 1 without hydrophobicity; pH 2.2 rank 1, pH 7 rank 1.
- **Measured HMF uptake:** 181 to 244 mg/g at the feed's HMF concentration, [10.1039/c6cc05864g](https://doi.org/10.1039/c6cc05864g). From its own paper, at that paper's pH, temperature and dose; not measured in this feed and not directly comparable with other papers.
- **Calculated:** opening 28.32 A, largest cavity 29.20 A, channels along a, b, c; geometric packing 743 mg/g; 5.36 mmol/g aromatic faces, 2.76 hydrogen-bond donors, 1.84 acceptors within reach; hydrophobicity 3.31 with PACMAN's and 5.47 with EQeq's charges.
- **Stability in water:** pH 2.2: published evidence that it survives, for the exact MOF. Called acid-stable; it protects insulin in stomach acid. A second study says the same (10.1021/acsami.2c18452, abstract). Neither abstract gives the pH or the time. pH 7: published evidence that it survives, for the exact MOF. Stable to linker hydrolysis in water but collapses when activated from water; exchange to a low-capillary-force solvent such as acetone avoids it. Main source: [10.1021/jacs.8b02089](https://doi.org/10.1021/jacs.8b02089), [10.1039/c4cc02401j](https://doi.org/10.1039/c4cc02401j).
- **HMF against levulinic acid:** fit ratio 0.99 (shape only); UNVALIDATED BINDING ESTIMATE: HMF -132, levulinic acid -194, water -91 kJ/mol.
- **Warnings:** Zr node with 2.7 of 4 carboxylate oxygens per metal: its other sites may bind levulinic or formic acid instead of HMF.
- **How steady is its place?** In the first ten in 100.0% of 5,000 random weightings (ranks 1 to 7); with EQeq's charges it moves by -1 places.

### 2. hMOF-5053197

- **Source:** hmof_sample, `hMOF-5053197.cif`; 1 source file; identifier S424309cc499cc68; formula C32H17F15N6O8Zn2.
- **Made?** hypothetical. hMOF structures were assembled by computer from building blocks (DOI 10.1038/nchem.1192). Nothing says that this one was made.
- **Place:** rank 2 by unweighted tier; unweighted tier 1; rank 1 by the equal-weight score and 3 without hydrophobicity; pH 2.2 FAIL, pH 7 rank 2.
- **Calculated:** opening 6.30 A, largest cavity 9.19 A, channels along a, c; geometric packing 252 mg/g; 2.91 mmol/g aromatic faces, 0.00 hydrogen-bond donors, 3.89 acceptors within reach; hydrophobicity 5.48 with PACMAN's and 1.85 with EQeq's charges.
- **Stability in water:** pH 2.2: published breakdown, for a related metal-linker class. pH 7: unknown. Class evidence, not a test of this framework. MOF-5(Zn) and HKUST-1(Cu) are classed as water sensitive (10.1021/acs.chemrev.9b00746, full text); most Cu-O frameworks are described as prone to hydrolysis and Zn-MOF-74 as water sensitive (10.1039/d3sc06076d, full text); HKUST-1 is second-last of nine in acid and base (10.1016/j.micromeso.2015.11.055). Exceptions are published, so an individual framework may be excluded wrongly. Main source: [10.1039/d3sc06076d](https://doi.org/10.1039/d3sc06076d).
- **HMF against levulinic acid:** fit ratio 0.77 (shape only); binding not estimated yet.
- **Warnings:** accessible tertiary amine groups may attract levulinic and formic acid; never made as far as its source says.
- **How steady is its place?** In the first ten in 100.0% of 5,000 random weightings (ranks 1 to 4); with EQeq's charges it moves by +2 places.

### 3. CAVRAU

- **Source:** CSD-modified, `2012[Zn][crs]3[ASR]1.cif`; 1 source file; identifier S5a3d14c13721646; formula C36H31N9O13Zn5.
- **Made?** made. The crystal structure was reported in 10.1039/c2dt12059c; its collection's table names the paper.
- **Place:** rank 3 by unweighted tier; unweighted tier 1; rank 3 by the equal-weight score and 3 without hydrophobicity; pH 2.2 FAIL, pH 7 rank 3.
- **Calculated:** opening 6.43 A, largest cavity 8.06 A, channels along a; geometric packing 154 mg/g; 4.00 mmol/g aromatic faces, 0.89 hydrogen-bond donors, 0.00 acceptors within reach; hydrophobicity 4.54 with PACMAN's and 3.91 with EQeq's charges.
- **Stability in water:** pH 2.2: published breakdown, for a related metal-linker class. pH 7: unknown. Class evidence, not a test of this framework. MOF-5(Zn) and HKUST-1(Cu) are classed as water sensitive (10.1021/acs.chemrev.9b00746, full text); most Cu-O frameworks are described as prone to hydrolysis and Zn-MOF-74 as water sensitive (10.1039/d3sc06076d, full text); HKUST-1 is second-last of nine in acid and base (10.1016/j.micromeso.2015.11.055). Exceptions are published, so an individual framework may be excluded wrongly. Main source: [10.1039/d3sc06076d](https://doi.org/10.1039/d3sc06076d).
- **HMF against levulinic acid:** fit ratio 1.22 (shape only); binding not estimated yet.
- **Warnings:** none raised.
- **How steady is its place?** In the first ten in 100.0% of 5,000 random weightings (ranks 2 to 5); with EQeq's charges it moves by -1 places.

### 4. d4dt01568a2_FSR_pacman

- **Source:** SI, `d4dt01568a2_FSR_pacman.cif`; 1 source file; identifier S404e01ee0040be2; formula C108H36Cu24N48O128PW12.
- **Made?** made. The crystal structure was reported in 10.1039/d4dt01568a; the file is named after the article's supporting information, a rule that is right for 2373 of 2390 tabulated files.
- **Place:** rank 4 by unweighted tier; unweighted tier 1; rank 4 by the equal-weight score and 2 without hydrophobicity; pH 2.2 FAIL, pH 7 rank 4.
- **Calculated:** opening 5.26 A, largest cavity 20.98 A, channels along a, b, c; geometric packing 161 mg/g; 3.07 mmol/g aromatic faces, 0.00 hydrogen-bond donors, 2.75 acceptors within reach; hydrophobicity 3.31 with PACMAN's and 1.85 with EQeq's charges.
- **Stability in water:** pH 2.2: published breakdown, for a related metal-linker class. pH 7: unknown. Class evidence, not a test of this framework. MOF-5(Zn) and HKUST-1(Cu) are classed as water sensitive (10.1021/acs.chemrev.9b00746, full text); most Cu-O frameworks are described as prone to hydrolysis and Zn-MOF-74 as water sensitive (10.1039/d3sc06076d, full text); HKUST-1 is second-last of nine in acid and base (10.1016/j.micromeso.2015.11.055). Exceptions are published, so an individual framework may be excluded wrongly. Main source: [10.1039/d3sc06076d](https://doi.org/10.1039/d3sc06076d).
- **HMF against levulinic acid:** fit ratio 0.99 (shape only); binding not estimated yet.
- **Warnings:** its charge balance could not be determined; hydrogens seem to be missing on oxygen or nitrogen; a separate metal complex was kept in the pores.
- **How steady is its place?** In the first ten in 100.0% of 5,000 random weightings (ranks 3 to 7); with EQeq's charges it moves by +0 places.

### 5. cm8b00611_si_005_5_FSR_pacman

- **Source:** coremof2024, `2018[Ag][sql]2[FSR]6.cif`; 1 source file; identifier S3cd4e6a985c57ab; formula C30H41Ag5F3N2O5PS3.
- **Made?** made. The crystal structure was reported in 10.1021/acs.chemmater.8b00611; its collection's table names the paper.
- **Place:** rank 5 by unweighted tier; unweighted tier 2; rank 5 by the equal-weight score and 7 without hydrophobicity; pH 2.2 FAIL, pH 7 rank 5.
- **Calculated:** opening 5.43 A, largest cavity 6.74 A, channels along a, b; geometric packing 83 mg/g; 0.00 mmol/g aromatic faces, 0.00 hydrogen-bond donors, 0.41 acceptors within reach; hydrophobicity 5.32 with PACMAN's and 0.30 with EQeq's charges.
- **Stability in water:** pH 2.2: published breakdown, for a related metal-linker class. pH 7: unknown. Class evidence, not a test of this framework. MOF-5(Zn) and HKUST-1(Cu) are classed as water sensitive (10.1021/acs.chemrev.9b00746, full text); most Cu-O frameworks are described as prone to hydrolysis and Zn-MOF-74 as water sensitive (10.1039/d3sc06076d, full text); HKUST-1 is second-last of nine in acid and base (10.1016/j.micromeso.2015.11.055). Exceptions are published, so an individual framework may be excluded wrongly. Main source: [10.1039/d3sc06076d](https://doi.org/10.1039/d3sc06076d).
- **HMF against levulinic acid:** fit ratio 2.11 (shape only); binding not estimated yet.
- **Warnings:** toxic metal: Ag (class 2B, toxic depending on the route) in ICH Q3D(R2); scarce in the Earth's crust: Ag 0.075 mg/kg; layers held together by weak forces: the pores exist only as long as the packing does; its charge balance could not be determined.
- **How steady is its place?** In the first ten in 100.0% of 5,000 random weightings (ranks 2 to 7); with EQeq's charges it moves by +4 places.

### 6. d0cc03472j2_4_FSR_pacman

- **Source:** coremof2024, `d0cc03472j2_4_FSR_pacman.cif`; 1 source file; identifier Sb76a5d659ecea04; formula C33H19Ag3N3O6.
- **Made?** made. The crystal structure was reported in 10.1039/d0cc03472j; the file is named after the article's supporting information, a rule that is right for 2373 of 2390 tabulated files.
- **Place:** rank 6 by unweighted tier; unweighted tier 2; rank 6 by the equal-weight score and 5 without hydrophobicity; pH 2.2 FAIL, pH 7 rank 6.
- **Calculated:** opening 5.71 A, largest cavity 6.63 A, channels along b; geometric packing 45 mg/g; 0.86 mmol/g aromatic faces, 0.00 hydrogen-bond donors, 1.14 acceptors within reach; hydrophobicity 5.02 with PACMAN's and 3.71 with EQeq's charges.
- **Stability in water:** pH 2.2: published breakdown, for a related metal-linker class. pH 7: unknown. Class evidence, not a test of this framework. MOF-5(Zn) and HKUST-1(Cu) are classed as water sensitive (10.1021/acs.chemrev.9b00746, full text); most Cu-O frameworks are described as prone to hydrolysis and Zn-MOF-74 as water sensitive (10.1039/d3sc06076d, full text); HKUST-1 is second-last of nine in acid and base (10.1016/j.micromeso.2015.11.055). Exceptions are published, so an individual framework may be excluded wrongly. Main source: [10.1039/d3sc06076d](https://doi.org/10.1039/d3sc06076d).
- **HMF against levulinic acid:** fit ratio 2.42 (shape only); binding not estimated yet.
- **Warnings:** toxic metal: Ag (class 2B, toxic depending on the route) in ICH Q3D(R2); scarce in the Earth's crust: Ag 0.075 mg/kg; layers held together by weak forces: the pores exist only as long as the packing does; the crystal is disordered; the most occupied alternative was used.
- **How steady is its place?** In the first ten in 100.0% of 5,000 random weightings (ranks 3 to 8); with EQeq's charges it moves by +1 places.

### 7. c9dt01677e2_2_FSR_pacman

- **Source:** coremof2024, `c9dt01677e2_2_FSR_pacman.cif`; 1 source file; identifier Sae88bdf4f1f4502; formula C22H9CuNO10.
- **Made?** made. The crystal structure was reported in 10.1039/c9dt01677e; the file is named after the article's supporting information, a rule that is right for 2373 of 2390 tabulated files.
- **Place:** rank 7 by unweighted tier; unweighted tier 2; rank 7 by the equal-weight score and 6 without hydrophobicity; pH 2.2 FAIL, pH 7 rank 7.
- **Calculated:** opening 7.62 A, largest cavity 8.18 A, channels along c; geometric packing 51 mg/g; 0.33 mmol/g aromatic faces, 0.00 hydrogen-bond donors, 3.91 acceptors within reach; hydrophobicity 2.23 with PACMAN's and 4.92 with EQeq's charges.
- **Stability in water:** pH 2.2: published breakdown, for a related metal-linker class. pH 7: unknown. Class evidence, not a test of this framework. MOF-5(Zn) and HKUST-1(Cu) are classed as water sensitive (10.1021/acs.chemrev.9b00746, full text); most Cu-O frameworks are described as prone to hydrolysis and Zn-MOF-74 as water sensitive (10.1039/d3sc06076d, full text); HKUST-1 is second-last of nine in acid and base (10.1016/j.micromeso.2015.11.055). Exceptions are published, so an individual framework may be excluded wrongly. Main source: [10.1039/d3sc06076d](https://doi.org/10.1039/d3sc06076d).
- **HMF against levulinic acid:** fit ratio 0.73 (shape only); binding not estimated yet.
- **Warnings:** bare, Lewis-acidic Cu sites; they may bind levulinic or formic acid instead of HMF and carry water in use; the formula balances only if hydrogens are missing; hydrogens seem to be missing on oxygen or nitrogen.
- **How steady is its place?** In the first ten in 100.0% of 5,000 random weightings (ranks 5 to 8); with EQeq's charges it moves by -3 places.

### 8. c8ce01015c2_3_ion_pacman

- **Source:** coremof2024, `2019[Gd][flu]3[ION]1.cif`; 1 source file; identifier S5fd3c23cbaa9133; formula C31H31BrF3GdN3O11S.
- **Made?** made. The crystal structure was reported in 10.1039/c8ce01015c; its collection's table names the paper.
- **Place:** rank 8 by unweighted tier; unweighted tier 2; rank 9 by the equal-weight score and 8 without hydrophobicity; pH 2.2 rank 2, pH 7 rank 8.
- **Calculated:** opening 6.30 A, largest cavity 7.28 A, channels along a; geometric packing 72 mg/g; 0.00 mmol/g aromatic faces, 2.11 hydrogen-bond donors, 0.00 acceptors within reach; hydrophobicity 1.95 with PACMAN's and none with EQeq's charges.
- **Stability in water:** pH 2.2: unknown. pH 7: unknown. No class evidence retrieved.
- **HMF against levulinic acid:** fit ratio 0.76 (shape only); binding not estimated yet.
- **Warnings:** its charge balance could not be determined; counterions kept in the pores.
- **How steady is its place?** In the first ten in 100.0% of 5,000 random weightings (ranks 6 to 10); no second charge method for it.

### 9. WEBKOD

- **Source:** CSD_MOF_Collection, `webkod_P1_charged_H.cif`; 1 source file; identifier S87f6bc1a14b5048; formula C32H25Cd3N5O11.
- **Made?** unknown. Named after CSD refcode WEBKOD. The paper was not identified here, and an entry in a database alone is not taken as proof of synthesis.
- **Place:** rank 9 by last: HMF fits only if atoms overlap by up to 0.4 A; unweighted tier 3; rank 7 by the equal-weight score and 9 without hydrophobicity; pH 2.2 FAIL, pH 7 rank 9.
- **Calculated:** opening 4.66 A, largest cavity 6.33 A, channels along a, b; geometric packing 0 mg/g; 0.00 mmol/g aromatic faces, 0.00 hydrogen-bond donors, 0.00 acceptors within reach; hydrophobicity 5.03 with PACMAN's and 5.81 with EQeq's charges.
- **Stability in water:** pH 2.2: published breakdown, for a related metal-linker class. pH 7: unknown. Class evidence, not a test of this framework. MOF-5(Zn) and HKUST-1(Cu) are classed as water sensitive (10.1021/acs.chemrev.9b00746, full text); most Cu-O frameworks are described as prone to hydrolysis and Zn-MOF-74 as water sensitive (10.1039/d3sc06076d, full text); HKUST-1 is second-last of nine in acid and base (10.1016/j.micromeso.2015.11.055). Exceptions are published, so an individual framework may be excluded wrongly. Main source: [10.1039/d3sc06076d](https://doi.org/10.1039/d3sc06076d).
- **HMF against levulinic acid:** fit ratio 3.00 (shape only); binding not estimated yet.
- **Warnings:** toxic metal: Cd (class 1, human toxicant) in ICH Q3D(R2); scarce in the Earth's crust: Cd 0.15 mg/kg; its charge balance could not be determined.
- **How steady is its place?** In the first ten in 100.0% of 5,000 random weightings (ranks 3 to 9); with EQeq's charges it moves by -1 places.

### 10. KUDLUR

- **Source:** CSD-modified, `2009[CuDy][stp]3[FSR]1.cif`; 1 source file; identifier Sa0897ddd0fb8bd1; formula C24H30Cu3Dy2N6O24.
- **Made?** made. The crystal structure was reported in 10.1016/j.ica.2009.02.040; its collection's table names the paper.
- **Place:** rank 10 by last: HMF fits only if atoms overlap by up to 0.4 A; unweighted tier 3; rank 10 by the equal-weight score and 9 without hydrophobicity; pH 2.2 FAIL, pH 7 rank 10.
- **Calculated:** opening 5.01 A, largest cavity 7.15 A, channels along c; geometric packing 0 mg/g; 0.00 mmol/g aromatic faces, 0.00 hydrogen-bond donors, 0.00 acceptors within reach; hydrophobicity 2.19 with PACMAN's and 5.08 with EQeq's charges.
- **Stability in water:** pH 2.2: published breakdown, for a related metal-linker class. pH 7: unknown. Class evidence, not a test of this framework. MOF-5(Zn) and HKUST-1(Cu) are classed as water sensitive (10.1021/acs.chemrev.9b00746, full text); most Cu-O frameworks are described as prone to hydrolysis and Zn-MOF-74 as water sensitive (10.1039/d3sc06076d, full text); HKUST-1 is second-last of nine in acid and base (10.1016/j.micromeso.2015.11.055). Exceptions are published, so an individual framework may be excluded wrongly. Main source: [10.1039/d3sc06076d](https://doi.org/10.1039/d3sc06076d).
- **HMF against levulinic acid:** fit ratio 0.18 (shape only); binding not estimated yet.
- **Warnings:** bare, Lewis-acidic Dy sites; they may bind levulinic or formic acid instead of HMF and carry water in use; accessible secondary amine groups may attract levulinic and formic acid.
- **How steady is its place?** In the first ten in 100.0% of 5,000 random weightings (ranks 9 to 10); with EQeq's charges it moves by -1 places.

### How the order is made

Frameworks with a measured HMF uptake come first, by that uptake (1 here). The others follow by unweighted tiers over packed room, aromatic faces, hydrogen-bonding sites and hydrophobicity: tier 1 holds those that no other framework matches or beats on all four. Inside a tier the equal-weight score settles the listing. Frameworks that HMF fits into only if atoms overlap by up to 0.4 A (2 here) come last, because their rigid crystal has no room for it. Hydrophobicity's benefit is contested, so a ranking without it stands beside the score.

## Comparison with experiment

Measured: how much more HMF than levulinic acid a powder takes up from a mixture, per unit of starting concentration. Calculated: how much more often a random placement of HMF fits than one of levulinic acid. The second knows only shape. Agreement would not prove it right, and nothing was adjusted to improve it.

| framework | measured selectivity | source | conditions | calculated fit ratio | binding, HMF minus levulinic acid (kJ/mol) | structure used | result |
|---|---|---|---|---|---|---|---|
| UiO-66 | 0.923 | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) | 30 C, 2 h, pH not stated; with formic acid, fructose, levulinic acid | none | none | none | no open crystal structure of it was identified among the supplied files; none was put in its place |
| HKUST-1 | 4.200 | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) | 30 C, 2 h, pH not stated; with levulinic acid | none | none | none | no open crystal structure of it was identified among the supplied files; none was put in its place |
| MIL-100(Al) | 1.182 | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) | 30 C, 2 h, pH not stated; with formic acid, fructose, levulinic acid | none | none | none | no open crystal structure of it was identified among the supplied files; none was put in its place |
| MOF-808 | 0.017 | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) | 30 C, 2 h, pH not stated; with formic acid, fructose, levulinic acid | none | none | none | no open crystal structure of it was identified among the supplied files; none was put in its place |

The mixtures were 20 g/L HMF with 5 g/L of each other solute at 30 C for 2 h. The screening feed has 5 g/L HMF beside 20 g/L levulinic acid at 25 C, so none of these values is directly comparable with it. The selectivities were worked out from printed uptakes and starting concentrations (supporting information only), except where the paper prints them.

### Where four known frameworks land

| framework | structures | status | pH 2.2 | pH 7 | rank | tier | why, and warnings |
|---|---|---|---|---|---|---|---|
| NU-1000 | 1 | PASS | PASS | PASS | 1 | 1 | Zr node with 2.7 of 4 carboxylate oxygens per metal: its other sites may bind levulinic or formic acid instead of HMF |
| UiO-66 | 0 | not in this run |  |  |  |  |  |
| ZIF-8 | 0 | not in this run |  |  |  |  |  |
| HKUST-1 | 0 | not in this run |  |  |  |  |  |

## How firm is the order?

- **Weights.** Of the first ten by the equal-weight score, the share of 5,000 random weightings that keep each in the first ten: hMOF-5053197 100%, NU-1000 100%, CAVRAU 100%, d4dt01568a2_FSR_pacman 100%, cm8b00611_si_005_5_FSR_pacman 100%, d0cc03472j2_4_FSR_pacman 100%, c9dt01677e2_2_FSR_pacman 100%, WEBKOD 100%, c8ce01015c2_3_ion_pacman 100%, KUDLUR 100%.
- **Without hydrophobicity.** In the first ten of the score both with and without it: NU-1000, hMOF-5053197, CAVRAU, d4dt01568a2_FSR_pacman, cm8b00611_si_005_5_FSR_pacman, d0cc03472j2_4_FSR_pacman, c9dt01677e2_2_FSR_pacman, c8ce01015c2_3_ion_pacman, WEBKOD, KUDLUR.
- **Other charges.** EQeq's charges give a second hydrophobicity for 9 frameworks. The place in the equal-weight ranking moves by 1 at the median and 4 at most. Every value is in `ranking.csv`.
- **Frameworks that stay near the top whatever is chosen** (tiers, equal weights, without hydrophobicity, EQeq's charges, random weights): 9 stay in the first 10 (NU-1000, hMOF-5053197, CAVRAU, d4dt01568a2_FSR_pacman, cm8b00611_si_005_5_FSR_pacman, d0cc03472j2_4_FSR_pacman, c9dt01677e2_2_FSR_pacman, WEBKOD, KUDLUR); 9 stay in the first 25 (NU-1000, hMOF-5053197, CAVRAU, d4dt01568a2_FSR_pacman, cm8b00611_si_005_5_FSR_pacman, d0cc03472j2_4_FSR_pacman, c9dt01677e2_2_FSR_pacman, WEBKOD, KUDLUR); 9 stay in the first 50; 9 stay in the first 100. The column `stays_near_the_top` in `ranking.csv` marks them.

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

**CoRE MOF 2024.** All 1,472 entries of the original screen were read again from their CIFs and put through the new checks. The original pipeline passed 291 at pH 2.2 and 786 at pH 7; the new checks pass 316 and 835. The two are **not the same**, because the brief for this command changed several rules. Limits were not moved to bring them together.

| reason | pH 2.2 | pH 7 |
|---|---|---|
| same verdict | 1370 | 1168 |
| MOFChecker | 0 | 1 |
| charge rule | 17 | 44 |
| disorder | 1 | 1 |
| placement search | 1 | 2 |
| review margin | 61 | 227 |
| structure check | 4 | 4 |
| unbound molecules | 18 | 25 |

Every differing entry is listed with its explanation in `validation/core2024_differences.csv`. Unexplained: none.

Pore sizes: 100 entries drawn at random were run through Zeo++ at full accuracy and compared with the limiting diameter CoRE tabulates. Median difference 0.0000 A; 92 agree within 0.01 A and 100 within 0.1 A. Of the 330 entries whose opening lies close to one of the limits, 328 agree within 0.1 A.

**hMOF.** hMOF, hypothetical MOFs assembled by computer (Wilmer 2012, DOI 10.1038/nchem.1192), served by MOFX-DB (Bobbitt 2023, DOI 10.1021/acs.jced.2c00583), version dc8a0295db, read on 2026-12-29; 690 pages of 200 entries listed on that day. Licence: none stated on the pages read; the site asks to be cited. 20 entries were drawn at random (seed 20261229) and fetched one by one; the database itself was not downloaded. 20 distinct structures, 20 hypothetical, 0 made.

Verdicts: 5 REVIEW, 8 FAIL, 7 PASS. The database tabulates pore sizes of its own; they were used only for this comparison. All tabulated values of this sample end in .25 or .75: they come in steps of 0.5 A, so agreement within half a step, 0.25 A, is as good as this check gets. **Largest cavities agree:** median difference 0.22 A, 13 of 20 within half a step. **Limiting diameters do not:** median 1.25 A, largest 4.19 A, 5 of 20 within half a step, and the table's value is mostly the larger one. The pages read do not say how the table was computed, so this difference stays **unexplained**. Zeo++ as used here reproduces CoRE MOF 2024's limiting diameters. `validation/second_database.csv` lists every entry.

## Heavy calculations


Every energy here is an UNVALIDATED BINDING ESTIMATE. It stands beside the ranking and never changes it.

- **Binding estimate.** One method for HMF, levulinic acid and water. A classical model finds places for the molecule in the rigid, dry framework; the machine-learned potential UMA picks the best of them and relaxes the molecule there. The energy is that of framework and molecule together minus that of the same atoms with every link between the two cut. It leaves out solvent, strain of the molecule and temperature. For these three molecules in ZIF-8 and UiO-66 this recipe came within its set limit of DFT, but it failed both measured isotherms, so it does not predict uptake.
- **DFT check.** PBE-D3(BJ) with counterpoise correction at the same geometry, where the framework is small and has no open-shell metal.
- **Order.** A framework is finished before the next one starts. A stopped queue goes on with the first missing job; a failed job is recorded with its reason and the queue goes on.

- Ranked frameworks: 10. Jobs: 60, of which 4 completed, 0 failed, 10 not applicable, 56 queued.
- Highest rank with every job finished: none. Highest rank with all three binding estimates: 1.
- Next: rank 1, Sde1248e48e43794, dft HMF.
- The queue stopped because no time was given to it.
- Machine: {"cores": 10, "memory_GiB": 24.0, "free_disk_GiB": 79.9, "load": [3.2, 3.7, 4.8], "cp2k": true, "uma": true}.
- GCMC and MD are not in the queue: the classical model has failed its two measured isotherms, and a stage that fails its validation returns nothing.
- At pH 7 levulinic acid is the levulinate ion. A single ion in a periodic cell needs a counterion or a charge correction, and neither UMA's task nor the classical model was tested for ions.

## What can be trusted, and how far

| kind | what |
|---|---|
| calculated directly | pore diameters, surface and volume (Zeo++); whether a rigid HMF fits; contacts within reach; geometric packing; formula and charge balance |
| measured, from papers | HMF uptake and selectivity of the named frameworks, each with its DOI and conditions; most stability evidence |
| supported by literature, not by a test of this framework | stability taken from the metal-linker class; warnings on bare metals, open nodes and amines |
| estimated | water's affinity from a classical model with PACMAN's or EQeq's charges in a rigid dry pore; likely surface charge at pH 7; electrostatic potential |
| not validated | every binding energy; the ranking itself |
| missing | HMF isotherms for nearly all frameworks; simulated uptake and selectivity, because the classical model failed its two measured isotherms; levulinate at pH 7; kinetics and regeneration of untested frameworks |

Little confidence should be placed in the exact order. The checks remove structures that cannot hold HMF or that are known to fall apart; the ranking says which of the remaining ones offer HMF more room and more contacts. It says nothing certain about how much HMF they take up from water beside four times as much levulinic acid.

First experiments worth doing: powder diffraction before and after a day in the real feed at each pH; HMF uptake from water at 5 g/L; then the same with 20 g/L levulinic acid present, because that competitor decides whether the separation works.

## Files

`structures/` holds the cleaned CIF, the copy used for calculations and the full record of the first ranked frameworks; `--export ID` writes any other.

`ranking.csv`, `failed.csv`, `review.csv`, `unknown_stability.csv`, `not_assessed.csv`, `structures.csv` (every structure with every source file), `dataset_manifest.csv`, `dataset_summary.csv`, `heavy_computation_queue.csv`, one folder per collection under `datasets/`. `store.sqlite` holds the cleaned structures, their audit trails and every stage's record with the hash of what it depends on.
