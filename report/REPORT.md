# Which published MOFs could recover HMF from this biorefinery feed?

The feed holds 5.0 g/L 5-hydroxymethylfurfural (HMF), 20.3 g/L levulinic acid, 9.1 g/L formic acid and 9.9 g/L glucose in water at 298 K ([10.1021/acsomega.1c01894](https://doi.org/10.1021/acsomega.1c01894)). Its acids put it at pH 2.2. The pipeline screened 1,472 crystal structures (1,211 different frameworks) from the open part of the CoRE MOF 2024 database, and collected the published HMF measurements that could be found on 16 MOFs, 4 of which are in the database.

Two cases are ranked. The main one is the feed as it is: taking HMF out early keeps the acid from destroying it. The second is the feed neutralised to pH 7, which helps the separation but can only follow the reaction.

## The answer

**No published MOF can be recommended for this feed yet.** None has been shown to take up HMF, prefer it to levulinic acid, survive pH 2.2 and keep its capacity over cycles. Every measured framework that passes the checks still lacks at least two pieces of that evidence.

- **Closest for the acidic feed: NU-1000**, which takes up 181 to 244 mg/g at the feed's HMF concentration, then **MIL-53(Al)-BPDC**, 129 to 132 mg/g. NU-1000 is reported to survive stomach acid, without a stated pH; MIL-53(Al)-BPDC is reported stable from pH 2 to 11. Neither has been tested against levulinic or formic acid, or over repeated cycles.
- **Highest uptake in the ranking, but doubtful in acid: MIL-53(Al)-TDC**, 270 to 275 mg/g. It partly decomposes at pH 1, and nothing between pH 1 and plain water has been tested.
- **Levulinic acid is the obstacle.** It outweighs HMF 4 to 1 in the feed. UiO-66 and MIL-100(Al) hardly tell the two apart (selectivity 0.92 and 1.18), MOF-808 prefers the acid, and HKUST-1 (4.2) is reported to break down in water. The resin XAD761, measured in this very feed (3.0), would hold 0.75 g of HMF per gram of levulinic acid. The best factor found without raising the pH is 5.9, for the resin HCLR (quoted in another paper, pH not stated), which would give 1.5 g per gram.
- **Neutralising the feed is the strongest lever known.** On the BD-11 resin, going from pH 2.8 to 7.0 raised the selectivity for HMF over levulinic acid from 2.6 to 73, or from 1.8 to 39 by the same paper's isotherm fit. No MOF has been tested this way. At pH 7 MIL-53(Al)-TDC takes up the most HMF of the frameworks with published support for their stability.
- **60 untested frameworks pass every check for the acidic feed,** 11 of them in the first tier. That is an order for measuring them. It does not predict how much HMF they take up.
- **No uptake or selectivity is predicted by simulation.** The classical model misses both measured isotherms it was tested on: HMF binds 14 times too strong in NU-1000 and 2,000 times too weak in ZIF-8. The machine-learned model UMA fails the same test (58 times too strong in NU-1000, 4,200 times too weak in ZIF-8).

### What to measure first

1. NU-1000, MIL-53(Al)-BPDC and MIL-53(Al)-TDC in the full feed at pH 2.2: HMF, levulinic acid and formic acid together, then diffraction and dissolved metal after a day in the liquid.
2. The same three at pH 7.0. This would test the effect of pH on a MOF for the first time.
3. At least five uptake and ethanol-regeneration cycles on whichever framework passes.
4. From the untested list, PCN-228 series and Fe-HAF-1. They are the only two in the first tier with a published stability test, on themselves or a sister framework, that covers pH 2.2. PCN-228 series holds its place in the tier in only 20% of the trials.

## Ranking for the acidic feed (pH 2.2)

### Frameworks with a measured HMF uptake

They are ordered by uptake at the feed's 5.02 g/L HMF, read from each paper's own isotherm. Frameworks whose ranges overlap share a rank. All isotherms were measured with HMF alone in plain water and in different laboratories, so the order compares papers, not one experiment.

**Stability supported**

| Rank | Framework | HMF uptake at 5.02 g/L, mg/g | Stability evidence | Still to be measured | Uptake from |
| --- | --- | --- | --- | --- | --- |
| 1 | NU-1000 | 181 to 244 | tested itself, stomach acid ([10.1021/jacs.8b02089](https://doi.org/10.1021/jacs.8b02089), abstract only) | HMF against levulinic acid and formic acid; stability at pH 2.2; HMF capacity over repeated cycles | [10.1039/c6cc05864g](https://doi.org/10.1039/c6cc05864g) (full text) |
| 2 | MIL-53(Al)-BPDC | 129 to 132 | tested itself, pH 2 to 11 ([10.1039/c7nr06019j](https://doi.org/10.1039/c7nr06019j), abstract only) | HMF against levulinic acid and formic acid; HMF capacity over repeated cycles | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |

**Stability contested**

| Rank | Framework | HMF uptake at 5.02 g/L, mg/g | Stability evidence | Still to be measured | Uptake from |
| --- | --- | --- | --- | --- | --- |
| 1 | MIL-53(Al)-TDC | 270 to 275 | tested itself, pH 1 ([10.1039/c8ta04407d](https://doi.org/10.1039/c8ta04407d), full text) | HMF against levulinic acid and formic acid; stability at pH 2.2; HMF capacity over repeated cycles | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |
| 2 | MIL-53(Al)-NDC | 203 to 208 | judged by its class ([10.1039/c8ta04407d](https://doi.org/10.1039/c8ta04407d), full text) | HMF against levulinic acid and formic acid; stability at pH 2.2; HMF capacity over repeated cycles | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |
| 2 | CAU-23(Al) | 201 to 205 | tested on a sister framework, pH 1 ([10.1039/c8ta04407d](https://doi.org/10.1039/c8ta04407d), full text) | HMF against levulinic acid and formic acid; stability at pH 2.2; HMF capacity over repeated cycles | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |
| 4 | MIL-53(Al)-FA | 122 to 125 | judged by its class ([10.1039/c8ta04407d](https://doi.org/10.1039/c8ta04407d), full text) | HMF against levulinic acid and formic acid; stability at pH 2.2; HMF capacity over repeated cycles | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |

**Measured, but not ranked**

- **UiO-66** (not comparable): measured only beside three other solutes, with HMF at 20 mg/g at the start. Source: [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h).
- **MIL-100(Al)** (not comparable): measured only beside three other solutes, with HMF at 20 mg/g at the start. Source: [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h).
- **UiO-67-2AS(10)** (set aside): Not plausible as pore filling. The material's own pore volume, 0.07 cm³/g, holds about 84 mg/g of liquid HMF, and even the empty parent's 1.34 cm³/g holds about 1616. Something other than filling pores must be taking HMF out of solution: reaction with the amine, deposition outside the pores, or the assay. None of these has been tested, so the number is kept as published and not used to rank anything. Source: [10.1021/acssuschemeng.4c09346](https://doi.org/10.1021/acssuschemeng.4c09346).
- **MOF-808** (set aside): Beside any of fructose, formic acid or levulinic acid it takes the other solute, 41 to 58 times over HMF. Uptakes of 245, 155 and 303 mg/g for fructose, formic and levulinic acid were seen only in a search summary. Source: [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h).
- **ZIF-8** (excluded): Fully decomposed in under one hour at pH 4.5; the feed is more acidic. Evidence: [10.1021/acsomega.5c13152](https://doi.org/10.1021/acsomega.5c13152).
- **ZIF-93** (excluded): Azolate frameworks usually resist base but not acid, because protons bind azolates strongly. ZIF-8 is the tested member (10.1021/acsomega.5c13152). Evidence: [10.1039/c9sc03916c](https://doi.org/10.1039/c9sc03916c).
- **ZIF-90** (excluded): Azolate frameworks usually resist base but not acid, because protons bind azolates strongly. ZIF-8 is the tested member (10.1021/acsomega.5c13152). Evidence: [10.1039/c9sc03916c](https://doi.org/10.1039/c9sc03916c).
- **HKUST-1** (excluded): Films of HKUST-1 are called rather unstable in acidic, neutral and basic water. No pH in the abstract. The framework is also second-last of nine in acid and base (10.1016/j.micromeso.2015.11.055, search summary). Evidence: [10.3390/membranes11030207](https://doi.org/10.3390/membranes11030207).
- **MAF-5** (excluded): Azolate frameworks usually resist base but not acid, because protons bind azolates strongly. ZIF-8 is the tested member (10.1021/acsomega.5c13152). Evidence: [10.1039/c9sc03916c](https://doi.org/10.1039/c9sc03916c).
- **MAF-6** (excluded): Azolate frameworks usually resist base but not acid, because protons bind azolates strongly. ZIF-8 is the tested member (10.1021/acsomega.5c13152). Evidence: [10.1039/c9sc03916c](https://doi.org/10.1039/c9sc03916c).

**Uptake alone is not enough.** By its published fit, the activated carbon MSC-30 would take up 692 ± 23 mg/g at the feed's HMF concentration, more than any framework here. It is the negative control, because it also takes up 208 mg/g of glucose and 170 mg/g of fructose, where NU-1000 took none ([10.1039/c6cc05864g](https://doi.org/10.1039/c6cc05864g), full text). A ranking by uptake would put it first. So this order shows which frameworks hold much HMF, not which ones separate it.

### Untested frameworks to measure first

60 further frameworks pass every check and have some published support for stability in acid. For 47 of them that support is only for their class of metal and linker. They are sorted by four things that can be computed from structure:

- **HMF that fits:** molecules placed at random in the rigid crystal until no more fit. It is not an uptake: NU-1000 fits 827 mg/g and takes up 240.
- **Stackable faces:** aromatic rings of the framework that HMF's ring can lie against without a clash.
- **Hydrogen-bond sites:** framework donors and acceptors that HMF can reach without a clash.
- **Hydrophobicity:** how weakly the dry framework attracts water. Higher means more hydrophobic.

Tier 1 holds the frameworks that no other matches or beats on all four. There is no order inside a tier, and nothing is weighted, because only two measured frameworks in the database have a comparable uptake. "Stays in tier 1" is the share of trials in which the framework keeps its place while the values move within their errors and between two charge methods.

| Framework | Database entry | HMF that fits, mg/g | Stackable faces, mmol/g | Hydrogen-bond sites, mmol/g | Hydrophobicity | Stays in tier 1 | Stability evidence | Caution | Structure from |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PCN-228 series, nickel porphyrin with biphenyl arms | `2016[NiZr][ftw]3[ASR]1` | 887 | 5.1 | 1.0 | 4.8 | 20% | tested on a sister framework, pH 0 to 12 | The pH 0 to 12 test was made on PCN-230, another member of the series | [10.1021/ja5111317](https://doi.org/10.1021/ja5111317) |
| NU-1500-Fe | `2019[Fe][acs]3[ASR]1` | 616 | 0.0 | 6.9 | 5.1 | 51% | judged by its class | Its abstract reports stability in water for the chromium version only | [10.1021/jacs.8b13710](https://doi.org/10.1021/jacs.8b13710) |
| iron analogue of In-TATAB | `2020[Fe][nuc]3[ASR]1` | 877 | 13.9 | 13.0 | 4.9 | 100% | judged by its class | The paper's abstract describes only the indium framework; this is the second structure from the same paper | [10.1039/C9QM00644C](https://doi.org/10.1039/C9QM00644C) |
| Zr-sod-ZMOF-1 or -2 | `2020[Zr][sod]3[ASR]1` | 1,125 | 0.5 | 1.4 | 5.5 | 100% | judged by its class | none | [10.1021/jacs.0c10007](https://doi.org/10.1021/jacs.0c10007) |
| iron terephthalate with the net of MIL-88B | `2021[Fe][acs]3[ASR]1` | 373 | 6.7 | 17.8 | 5.0 | 51% | judged by its class | MIL-88 frameworks swell and shrink strongly and reversibly with the solvent, so the pore in water may not be the one in this crystal | [10.1039/D1MH01663F](https://doi.org/10.1039/D1MH01663F) |
| Fe-HAF-1 | `2020[Fe][tbo]3[ASR]1` | 781 | 8.7 | 24.6 | 4.3 | 100% | tested itself, pH 1 to 14 | Its charge balance could not be checked. Its crystals are negatively charged above pH 4 | [10.1021/jacs.0c01626](https://doi.org/10.1021/jacs.0c01626) |
| NU-1100 series, porphyrin with biphenyl arms | `2015[Zr][ftw]3[ASR]2` | 925 | 5.1 | 2.3 | 4.1 | 78% | judged by its class | The file lacks hydrogens on its metal node. Stability in water was tested on NU-1103, another member of the series | [10.1021/ja512973b](https://doi.org/10.1021/ja512973b) |
| NU-1100 series, porphyrin with phenylethynylphenyl arms | `2015[Zr][ftw]3[ASR]3` | 1,517 | 8.7 | 0.7 | 3.9 | 100% | judged by its class | The file lacks hydrogens on its metal node. Stability in water was tested on NU-1103, another member of the series | [10.1021/ja512973b](https://doi.org/10.1021/ja512973b) |
| NPF-200 | `2016[Zr][buh]3[ASR]1` | 928 | 12.1 | 1.2 | 2.9 | 92% | judged by its class | The file lacks hydrogens on its metal node | [10.1021/jacs.6b04608](https://doi.org/10.1021/jacs.6b04608) |
| iron framework from an imidazole study | `2017[Fe][fmz]3[ASR]1` | 536 | 11.1 | 7.4 | 5.0 | 51% | judged by its class | Pore inside HMF's size uncertainty band. The file does not say whether this is the parent framework or the one with imidazole bound to its iron | [10.1021/jacs.7b01559](https://doi.org/10.1021/jacs.7b01559) |
| zirconium tetracarboxylate with hydroxyl groups and the net of NU-1000 | `2017[Zr][csq]3[ASR]2` | 893 | 9.5 | 8.0 | -5.2 | 34% | judged by its class | Bare metal within HMF's reach; it carries water in use | [10.1021/jacs.7b09973](https://doi.org/10.1021/jacs.7b09973) |

4 more first-tier frameworks have contested stability in acid: MIL-53(Al) (`2019[Al][bpq]3[ASR]3`), MOF-520 (`2017[Al][fon]3[ASR]1`), MOF-520-BPDC (`2017[Al][skl]3[ASR]2`) and MFM-300 series, aluminium (`2021[Al][nan]3[ASR]23`). For 148 others no stability evidence was found, and 23 could not be packed with any HMF. All are listed in [shortlist_A.csv](shortlist_A.csv).

**How far to trust the tiers.** They do not separate the frameworks known to work: NU-1000 falls in tier 2 of 6 and UiO-66 in tier 1 of 6. Leaving out one of the four measures keeps 6 to 9 of the 11 first-tier frameworks. Changing the method for the atoms' charges keeps 7.

## Ranking if the feed is neutralised to pH 7

Levulinic and formic acid then carry a charge (99.6% and 99.95% of their molecules), and more frameworks survive. The price is leaving the acid that makes the HMF. The salts are a new risk: formate and levulinate may attack zirconium nodes, and that has not been tested.

**Stability supported**

| Rank | Framework | HMF uptake at 5.02 g/L, mg/g | Stability evidence | Still to be measured | Uptake from |
| --- | --- | --- | --- | --- | --- |
| 1 | MIL-53(Al)-TDC | 270 to 275 | tested itself, water ([10.1039/c8ta04407d](https://doi.org/10.1039/c8ta04407d), full text) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate; HMF capacity over repeated cycles | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |
| 2 | MIL-53(Al)-NDC | 203 to 208 | judged by its class ([10.1039/c8ta04407d](https://doi.org/10.1039/c8ta04407d), full text) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate; HMF capacity over repeated cycles | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |
| 2 | CAU-23(Al) | 201 to 205 | tested itself, water vapour ([10.1038/s41467-019-10960-0](https://doi.org/10.1038/s41467-019-10960-0), abstract only) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate; HMF capacity over repeated cycles | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |
| 2 | NU-1000 | 181 to 244 | tested itself, water ([10.1039/c4cc02401j](https://doi.org/10.1039/c4cc02401j), abstract only) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate; HMF capacity over repeated cycles | [10.1039/c6cc05864g](https://doi.org/10.1039/c6cc05864g) (full text) |
| 5 | MIL-53(Al)-BPDC | 129 to 132 | tested itself, pH 2 to 11 ([10.1039/c7nr06019j](https://doi.org/10.1039/c7nr06019j), abstract only) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate; HMF capacity over repeated cycles | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |
| 6 | MIL-53(Al)-FA | 122 to 125 | tested itself, water vapour ([10.1039/c8dt04688c](https://doi.org/10.1039/c8dt04688c), abstract only) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate; HMF capacity over repeated cycles | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |
| 7 | ZIF-93 | 73 | tested itself, water ([10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017), full text) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate; HMF capacity over repeated cycles | [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017) (full text) |
| 8 | ZIF-90 | 46 | tested itself, water ([10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017), full text) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate; HMF capacity over repeated cycles | [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017) (full text) |

**Stability contested**

| Rank | Framework | HMF uptake at 5.02 g/L, mg/g | Stability evidence | Still to be measured | Uptake from |
| --- | --- | --- | --- | --- | --- |
| 1 | ZIF-8 | 291 to 399 | tested itself, pH 6.5 ([10.1021/acsomega.5c13152](https://doi.org/10.1021/acsomega.5c13152), full text) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate | [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017) (full text) |

**Measured, but not ranked**

- **MIL-100(Al)** (not comparable): measured only beside three other solutes, with HMF at 20 mg/g at the start. Source: [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h).
- **HKUST-1** (not comparable): measured only beside one other solute, with HMF at 20 mg/g at the start. Source: [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h).
- **UiO-66** (not comparable): measured only beside three other solutes, with HMF at 20 mg/g at the start. Source: [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h).
- **UiO-67-2AS(10)** (set aside): Not plausible as pore filling. The material's own pore volume, 0.07 cm³/g, holds about 84 mg/g of liquid HMF, and even the empty parent's 1.34 cm³/g holds about 1616. Something other than filling pores must be taking HMF out of solution: reaction with the amine, deposition outside the pores, or the assay. None of these has been tested, so the number is kept as published and not used to rank anything. Source: [10.1021/acssuschemeng.4c09346](https://doi.org/10.1021/acssuschemeng.4c09346).
- **MAF-5** (set aside): Takes furfural and almost no HMF: 117 times more furfural per unit concentration. Source: [10.1021/acs.iecr.0c01415](https://doi.org/10.1021/acs.iecr.0c01415).
- **MAF-6** (set aside): Prefers furfural to HMF, 7.6 times per unit concentration. Source: [10.1021/acs.iecr.0c01415](https://doi.org/10.1021/acs.iecr.0c01415).
- **MOF-808** (set aside): Beside any of fructose, formic acid or levulinic acid it takes the other solute, 41 to 58 times over HMF. Uptakes of 245, 155 and 303 mg/g for fructose, formic and levulinic acid were seen only in a search summary. Source: [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h).

Of 106 untested frameworks with supporting evidence, 14 are in the first tier: 11 of those listed for the acidic feed, and MIL-53(Al) (`2019[Al][bpq]3[ASR]3`), Co(bdp) with a fluorinated linker (`2016[Co][pts]3[ASR]3`) and Co(bdp) with a modified linker (`2016[Co][pts]3[ASR]4`). For 457 more, no stability evidence was found. All are in [shortlist_B.csv](shortlist_B.csv).

## What was excluded, and why

| Check | Entries left, acidic feed | Frameworks left | Entries left, neutral feed | Frameworks left |
| --- | --- | --- | --- | --- |
| In the database | 1,472 | 1,211 | 1,472 | 1,211 |
| Structure is complete and its charge balances | 1,252 | 1,013 | 1,252 | 1,013 |
| HMF can enter the pores | 787 | 630 | 787 | 630 |
| No impossible bonds or overlapping atoms | 786 | 629 | 786 | 629 |
| No published breakdown at this pH | 291 | 243 | 786 | 629 |

A framework is excluded at the first check it fails, and every one is listed with its reason in [exclusions_A.csv](exclusions_A.csv) and [exclusions_B.csv](exclusions_B.csv).

- **Pore opening:** HMF's narrowest width is 4.14 Å. Anything narrower is rejected unless published work shows that molecules of HMF's size get in. 606 entries lie between 4.14 and 6.65 Å, where the answer depends on how HMF turns. They pass with a flag ([pore_size_band.csv](pore_size_band.csv)).
- **Acid:** 495 entries fail, 479 of them on evidence for their class of metal and linker and not for the framework itself.
- **Most likely wrong exclusions:** `2022[Nd][sql]2[ASR]1` (4.09 Å), `2016[Fe][hcb]2[ASR]1` (4.10 Å), `2020[Zn][nan]3[ASR]2` (4.12 Å) and `2022[Ce][sql]2[ASR]1` (4.12 Å) miss the pore limit by 0.05 Å or less and are not known to fail in acid. For 22 others the literature reports uptake of a molecule as large as HMF without showing that it went into the pores. UiO-66 was once rejected this way, and wrongly.

## Selectivity against the acids and sugars

Selectivity is the ratio of uptakes divided by the ratio of concentrations, for solutes measured together. 1 means no preference. Because the feed holds 4.0 times more levulinic acid than HMF by mass, a selectivity of 4 only gives equal weights on the adsorbent.

| Adsorbent | Kind | HMF over levulinic acid | HMF over formic acid | g HMF per g levulinic acid in this feed | pH | Source |
| --- | --- | --- | --- | --- | --- | --- |
| UiO-66 | MOF | 0.92 | 1.5 | 0.23 | not stated | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) (supporting information only) |
| MIL-100(Al) | MOF | 1.2 | 1.1 | 0.29 | not stated | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) (supporting information only) |
| HKUST-1 | MOF | 4.2 | 21.8 | 1 | not stated | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) (supporting information only) |
| MOF-808 | MOF | 0.017 | 0.024 | 0.0043 | not stated | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) (supporting information only) |
| BD-11 resin | polymer | 2.6 | 11.3 | 0.64 | 2.78 | [10.1016/j.seppur.2022.121756](https://doi.org/10.1016/j.seppur.2022.121756) (full text) |
| BD-11 resin | polymer | 73.0 | 72.2 | 18 | 7.02 | [10.1016/j.seppur.2022.121756](https://doi.org/10.1016/j.seppur.2022.121756) (full text) |
| XAD761 resin | polymer | 3.0 | 18.4 | 0.75 | feed's own | [10.1021/acsomega.1c01894](https://doi.org/10.1021/acsomega.1c01894) (full text) |
| amino biocarbon N-HC | carbon | 1.2 | 0.34 | 0.29 | not stated | [10.1016/j.colsurfa.2021.128187](https://doi.org/10.1016/j.colsurfa.2021.128187) (full text) |
| spherical activated carbon | carbon | 5.4 | `None` | 1.3 | not stated | [10.1039/d1gc00841b](https://doi.org/10.1039/d1gc00841b) (search summary only) |
| HCLR resin | polymer | 5.9 | no uptake of the acid seen | 1.5 | not stated | [10.1016/j.seppur.2023.123661](https://doi.org/10.1016/j.seppur.2023.123661) (quoted in another paper) |
| H-BEA zeolite | zeolite | 1.0 | 6.1 | 0.25 | not stated | [10.1021/la401138g](https://doi.org/10.1021/la401138g) (quoted in another paper) |

- **Sugars are the easy part.** No sugar uptake was detected on HKUST-1, NU-1000, UiO-66 and ZIF-8. MOF-808 is the exception: it takes fructose and both acids and leaves HMF in solution, so it could polish an HMF stream but not capture HMF.
- **Furfural** has been measured against HMF only on two zinc azolates, and both prefer furfural (MAF-5 by 117 to 1, MAF-6 by 7.6 to 1; [10.1021/acs.iecr.0c01415](https://doi.org/10.1021/acs.iecr.0c01415), quoted in another paper).
- **No selectivity is simulated.** That needs a model that reproduces measured isotherms, and neither model tested here does. The mixture run (HMF, both acids and water at this feed's composition) is written out for one framework and RASPA accepts it: see `results/competition.json`.
- All factors, with how each was obtained: [selectivity.csv](selectivity.csv).

### Does raising the pH help?

The prediction, written before it was tested: selectivity for HMF over levulinic acid rises as the pH passes the acid's pKa of 4.64, because the acid becomes a charged ion and HMF does not change.

The one mixture published on both sides of the pKa agrees. On the BD-11 resin the factor over levulinic acid went from 2.6 to 73.0 and over formic acid from 11.3 to 72.2 between pH 2.78 and 7.02 ([10.1016/j.seppur.2022.121756](https://doi.org/10.1016/j.seppur.2022.121756)). The size of the effect is uncertain: the paper's own isotherm fit gives 1.8 to 39 and 5.5 to 28, and neither set has a stated error. **It has not been tested on any MOF.** The resin's authors give two reasons: its surface turns negative above pH 3.37 and repels the ion, and the ion loses its hydrophobic contact. So the result supports the direction without proving the cause.

HMF itself needs no pH check. Its pKa is given as 12.89 ([10.1016/j.seppur.2022.121756](https://doi.org/10.1016/j.seppur.2022.121756), without a source), so at pH 7 only about 1 molecule in a million carries a charge.

## How fast HMF is taken up

Speed matters because HMF left in the acid turns into levulinic and formic acid. The times below come from different doses and particle sizes and can be compared only within one paper.

| Adsorbent | What was found | Conditions | Source |
| --- | --- | --- | --- |
| MIL-53(Al)-TDC | half of the 60 min uptake after 5 min, 90% after 14 min (read from the plot) | 25 °C, not stirred; concentration and dose not given | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |
| MIL-53(Al)-TDC and four relatives | in a column at 0.2 mL/min, HMF comes through after 153 min (MIL-53(Al)-TDC), 117 min (CAU-23(Al)), 93 min (MIL-53(Al)-NDC), 20 min (MIL-53(Al)-BPDC), 8 min (MIL-53(Al)-FA) | fixed bed; bed mass and feed not given, so the times compare only with each other | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |
| MIL-53(Al)-TDC | mass-transfer coefficient 22.36 L/(g h) | temperature and concentration not given in the abstract | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (abstract only) |
| MIL-53-TDC | 424.6 mg/g; about 90% of uptake within 5 min | furfural, not HMF | [10.1002/smll.202511849](https://doi.org/10.1002/smll.202511849) (abstract only) |
| ZIF-8 | equilibrium within 10 min for 47 nm particles; 4.1 and 13.4 um crystals are slower and follow pseudo-second-order kinetics (R2 0.9982 and 0.9944), constants only in a figure | 25 °C, 70 g/L at the start | [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017) (full text) |
| NU-1000 | no rate was measured | samples were mixed for at least 30 min at 297 K before analysis; no rate was measured | [10.1039/c6cc05864g](https://doi.org/10.1039/c6cc05864g) (full text) |
| UiO-67-2AS(10) | pseudo-second-order, 1003.8 mg/g and k 4.018e-3 (printed as g/(g min)), R 0.9991; pseudo-first-order fits badly, R 0.5213 | 25 °C, 50 g/L | [10.1021/acssuschemeng.4c09346](https://doi.org/10.1021/acssuschemeng.4c09346) (supporting information only) |
| MOF-808 | most of the uptake within 1 min; in a column HMF leaves first at 4.5 min, then fructose 13.5, formic acid 21.0 and levulinic acid 33.0 min | 30 °C, 10% of the feed concentration at the outlet | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) (supporting information only) |
| XAD761 resin | k2 0.0026 g/(mg min), 65.1 mg/g wet; equilibrium in 120 min at 288 K and 60 min at 318 K | 298 K, 2.71 g/L, 20 g/L resin | [10.1021/acsomega.1c01894](https://doi.org/10.1021/acsomega.1c01894) (full text) |
| BD-11 resin | equilibrium within 12 min at pH 2.78 and 20 min at pH 7.02 | 298 K, with levulinic and formic acid | [10.1016/j.seppur.2022.121756](https://doi.org/10.1016/j.seppur.2022.121756) (full text) |
| amino biocarbon N-HC | 70.9, 107.7, 134.7 and 166.3 mg/g at 10, 20, 50 and 60 min; still rising at 60 min | 25 °C, 30 mmol/L, alone | [10.1016/j.colsurfa.2021.128187](https://doi.org/10.1016/j.colsurfa.2021.128187) (full text) |

MIL-53(Al)-TDC and ZIF-8 are close to full in well under an hour, while the amino biocarbon is still filling. No rate has been published for NU-1000 with HMF.

## Capacity over repeated cycles

| Adsorbent | Solvent that removes HMF | HMF capacity in successive cycles, mg/g | Notes | Source |
| --- | --- | --- | --- | --- |
| ZIF-8 column | ethanol, 25 °C | 786, 798, 830 | Fed 49.5 to 54.5 g/L. The capacities count HMF held between the particles; without it the paper gives about 440 mg/g. 102% of the HMF fed was recovered. | [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017) (full text) |
| ZIF-8, ZIF-90 and ZIF-93 powders | ethanol, 2 mL for 50 mg, 1 h, 25 °C | `None` | No HMF left by infrared and the crystal structure kept, after one cycle. Heating under vacuum also works, at 60, 120 and 100 °C in that order. | [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017) (full text) |
| NU-1000 | water | `None` | The authors say HMF elutes with water; they give no figure and no second cycle. The diffraction pattern is unchanged after uptake. | [10.1039/c6cc05864g](https://doi.org/10.1039/c6cc05864g) (full text) |
| MOF-808 column | 0.5 M HCl 1 h, methanol 20 min, water 2 h, then the same again with water 10 h, 30 °C | `None` | It holds the impurities, so this removes acids and fructose, not HMF; 98% of the HMF passes through. Pore volume 0.691 before and 0.643 mL/g after five cycles. | [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) (supporting information only) |
| UiO-67-2AS(10) | ethanol, 12 h | `None` | Incomplete: about 61% desorbed with 10 mL of ethanol, 76% with 20 mL, 31% with methanol (read by eye). No second cycle in the SI. | [10.1021/acssuschemeng.4c09346](https://doi.org/10.1021/acssuschemeng.4c09346) (supporting information only) |
| MIL-53(Al)-TDC, CAU-23(Al) and relatives | `None` | `None` | No regeneration experiment in the SI. The main paper was not available. | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |
| amino biocarbon N-HC | ethyl acetate, 6 x 5 mL, 25 °C | 166, 148, 140, 140 | The third and fourth cycles are given as around 140 mg/g; about 90% of the HMF is recovered. | [10.1016/j.colsurfa.2021.128187](https://doi.org/10.1016/j.colsurfa.2021.128187) (full text) |
| BD-11 resin | `None` | `None` | No HMF signal in the infrared spectrum after desorption; the solvent and the capacity are not given in the main text. | [10.1016/j.seppur.2022.121756](https://doi.org/10.1016/j.seppur.2022.121756) (full text) |
| spherical activated carbon column | `None` | `None` | At least seven cycles. | [10.1039/d1gc00841b](https://doi.org/10.1039/d1gc00841b) (search summary only) |

**ZIF-8 is the only MOF with a published HMF capacity over more than one cycle,** and it does not survive the acidic feed. For every ranked framework the working capacity over cycles is `None`. Ethanol is the solvent with the best record. NU-1000 must not be dried straight from water: it collapses unless the water is first replaced with a solvent such as acetone ([10.1039/c4cc02401j](https://doi.org/10.1039/c4cc02401j), abstract only).

## Can any simulation be trusted here?

Before a model may predict anything, it has to reproduce two measured HMF isotherms, on NU-1000 and on ZIF-8, within the combined error of model and experiment. The limits were set before the runs and have not been changed. The number compared is the slope of the isotherm at low concentration. The classical model uses DREIDING and UFF for the framework's atoms, GAFF for HMF with charges fitted to its computed electrostatic potential, PACMAN charges for the framework, and the SMD water model for the cost of taking HMF out of water, which is counted once.

| Energy model | Framework | Modelled, L/kg | Measured, L/kg | Off by | Allowed factor | Passes |
| --- | --- | --- | --- | --- | --- | --- |
| Classical | NU-1000, as measured | 3,200 | 228 | 14 times too strong | 6.5 | **no** |
| Classical | NU-1000, as the database has it | 3,600 million | 228 | 16 million times too strong | 6.5 | **no** |
| Classical | ZIF-8 | 0.078 | 155 | 2,000 times too weak | 25 | **no** |
| Classical, published charges | ZIF-8 | 0.075 | 155 | 2,100 times too weak | 25 | **no** |
| UMA | NU-1000 | 13,000 | 228 | 58 times too strong | 7.5 | **no** |
| UMA | ZIF-8 | 0.037 | 155 | 4,200 times too weak | 30 | **no** |
| UMA, usual recipe | NU-1000 | 52 | 228 | 4.4 times too weak | 7.5 | **no**, though inside the limit (see below) |
| UMA, usual recipe | ZIF-8 | 12 | 155 | 13 times too weak | 30 | **no**, though inside the limit (see below) |

### Is UMA useful here?

UMA is Meta's machine-learned energy model. The supplied weights (`uma-s-1p2p1.pt`) match the published file, sit in `opt/uma/` and run on this Mac's graphics processor. Two tests were fixed before it was tried.

**Test 1, uptake: failed.** UMA took the place of the classical energies in the same isotherm calculation. HMF binds far too strongly in NU-1000 and far too weakly in ZIF-8 (table above). Missed binding sites do not explain it. In ZIF-8, letting HMF settle fully from its best sampled positions gains at most 9 kJ/mol, and 21 would be needed. In NU-1000 it finds stronger sites than were sampled, which only widens the miss. 3 of the 6 averages (three HMF shapes in two frameworks) had not converged, which counts as a failure by itself.

**The usual recipe only looks like a pass.** Interaction energies are normally the energy of the pair minus two separate runs. That puts UMA inside the limits on both frameworks (4.4 times too weak in NU-1000, 13 times too weak in ZIF-8). But the recipe's zero is wrong. With every link between HMF and the framework cut, it still gives +14 kJ/mol in NU-1000 and -15 to -14 in ZIF-8, where the answer must be zero. UMA binds too strongly in the first and too weakly in the second, so both errors happen to push it towards the experiment. A molecule placed at least 12 Å from any atom of NU-1000 shows the same fault: +12 to +20 kJ/mol for HMF, levulinic acid and water. The zero used here is the same set of atoms with those links cut. It was chosen before any comparison with experiment.

**Test 2, energies against DFT: not finished.** The guest was relaxed by UMA in a rigid framework, and its interaction energy was then computed by CP2K at that same geometry (PBE-D3(BJ), corrected for basis-set overlap). All values are in kJ/mol; more negative means stronger binding.

| Framework and guest | DFT | UMA | Classical | UMA, usual recipe |
| --- | --- | --- | --- | --- |
| ZIF-8 HMF | `None` | -72 | -71 | -87 |
| ZIF-8 levulinic acid | `None` | -63 | -67 | -69 |
| ZIF-8 water | `None` | -25 | -15 | -13 |
| UiO-66 HMF | `None` | -89 | -81 | -82 |
| UiO-66 levulinic acid | `None` | -85 | -98 | -84 |
| UiO-66 water | `None` | -42 | 171 | -30 |

**Verdict.** UMA cannot predict uptake here. Whether it can stand in for DFT is open. Nothing from UMA enters the ranking. UMA and the classical model were built in unrelated ways, yet both bind HMF too strongly in NU-1000 and too weakly in ZIF-8, and they lie closer to each other (factors of 4.2 and 2.1) than to the experiment. That suggests the fault lies in what they share: a rigid, dry, nearly empty pore. An error in HMF's computed hydration energy cannot be the whole reason, because it would move both frameworks the same way. This is a hypothesis; a simulation with moving linkers and water in the pore would test it.

## Does the screen keep the MOFs known to take up HMF?

Only 4 of the 16 MOFs with published HMF data are in the database, so the scores below rest on two to four frameworks. **A benchmark this small cannot support a claim about thousands of frameworks.**

| Feed | Benchmark set | Kept on the first run | Kept now | 95% limits | Still rejected |
| --- | --- | --- | --- | --- | --- |
| acidic | named in the brief | 1 of 2 | 1 of 2 | 1 to 99% | ZIF-8 |
| acidic | with the supplied papers | 1 of 4 | 2 of 4 | 7 to 93% | ZIF-8 and HKUST-1 |
| neutral | named in the brief | 2 of 2 | 2 of 2 | 16 to 100% | none |
| neutral | with the supplied papers | 3 of 4 | 4 of 4 | 40 to 100% | none |

Every rejected framework was looked into:

- **ZIF-8, acidic feed.** Upheld. ZIF-8's HMF measurements were made in water without added acid. A separate study finds it about 40% dissolved in 2 h at pH 6.5 and gone within 1 h at pH 4.5 in phosphate buffer (10.1021/acsomega.5c13152), and the feed here is at pH 2.2. Phosphate itself attacks ZIF-8, so the rate in this feed is not known; the direction is. The gate was not loosened.
- **HKUST-1, acidic feed.** Upheld, on evidence in water rather than in acid. Films of it are described as rather unstable in aqueous media (10.3390/membranes11030207, abstract). Powder kept part of its crystallinity after 1 to 5 h in water at 40 °C and had clearly changed by 24 h (10.1038/s41598-019-47314-1, search summary). Two papers disagree: unchanged after 12 h in water (10.1039/d1ra00942g, search summary) and stable to water vapour (10.1021/ie202325p, abstract). Its HMF uptake was lowest beside formic acid (148 mg/g against 243 beside fructose), and its crystallinity afterwards was not reported.
- **UiO-66, acidic feed.** Wrongly rejected at first. The pore gate judged the rigid crystal (4.077 Å against 4.137 Å), and the list of frameworks known to flex held only ZIF-8. Published work shows larger guests entering UiO-66 (10.1021/acs.jpcc.6b06148, 10.1021/la3004118). The list was completed by one standard for every rejected framework; the gate was not changed.
- **UiO-66, neutral feed.** Wrongly rejected at first, for two reasons: the pore gate, as in the acidic feed, and a stability test in phosphate buffer, which attacks zirconium nodes itself. The second call is now "contested".

- **Precision is `None`.** Precision needs published non-performers among the frameworks that were screened. MOF-808, MAF-5, MAF-6 are published to take other solutes instead of HMF, and none of them is in the database. Activated carbon, the negative control, is not a framework and was never screened; by uptake alone it would come first (see the ranking above).
- **Capacity check.** No published uptake exceeds what the pores can hold, with one exception: UiO-67-2AS(10) is published at up to 1,644 mg/g while its own pore volume holds about 84 mg/g of liquid HMF. The figure is kept as published and ranks nothing.
- **Stability gate.** In the acidic feed 37% of the database passes it and 2 of 4 benchmark frameworks do. The numbers are too small to show a difference.
- The benchmark with DOIs, conditions and fitted constants: [benchmark.csv](benchmark.csv).

## What holds HMF in the pores?

HMF was placed against every ring, donor, acceptor and metal of each framework, and a contact was counted only if nothing overlapped.

| Framework | Published HMF uptake, mg/g | Ring faces HMF can stack on | Donors it reaches | Acceptors it reaches | Random placements that fit | HMF surface covered |
| --- | --- | --- | --- | --- | --- | --- |
| NU-1000 | 181 to 244 at 5.02 g/L | 35 of 96 | 0 of 0 | 24 of 48 | 1 in 3 | 6% |
| ZIF-8 | 291 to 399 at 5.02 g/L | 0 of 24 | 0 of 0 | 0 of 0 | 1 in 58 | 55% |
| UiO-66 | 195, beside three other solutes | 0 of 12 | 0 of 4 | 0 of 24 | 1 in 152,200 | 91% |
| HKUST-1 | 148 to 243, beside one other solute | 8 of 16 | 0 of 0 | 48 of 48 | 1 in 30 | 40% |

Changing the search's settings one at a time changed a yes-or-no contact in at most 2 of the 21 frameworks tried.

- **Contacts in a rigid crystal do not explain uptake.** ZIF-8 and UiO-66 take up a lot of HMF and offer it no specific contact at all. Their rigid pore openings are narrower than HMF; published work shows such molecules getting in because the linkers move, which a rigid crystal does not show.
- **Hydrophobicity is contested.** The more hydrophobic ZIF-8 takes up more HMF than ZIF-90, and the computed water affinity has the same order (ZIF-90 1.6 to 4.6 times higher, depending on how its distorted crystal structure is repaired). Across five aluminium frameworks from one laboratory there is no such trend (rank correlation -0.3, p = 0.62). It is one of the four measures behind the tiers and excludes nothing.
- **Amines.** Of 806 frameworks checked, 21 carry primary amines, 20 secondary and 44 tertiary. HMF's aldehyde carbon can reach the nitrogen in 9, 9 and 0 of them.

### Does HMF form a bond with amine groups?

This is not assumed either way. HMF and amino acids form Schiff bases reversibly in heated model mixtures, with secondary amines as well as primary ones ([10.1021/jf200735c](https://doi.org/10.1021/jf200735c), abstract from PubMed). No equilibrium constant in water was found, so it stays `None`. Without it, a reaction barrier would say nothing about how much HMF is bound. In the acidic feed most amine groups carry a proton, which works against the bond.

**The test that would decide it** (designed here, not run; it needs a laboratory): take one framework with primary, with tertiary and with no amine groups, and measure HMF uptake on each at pH 7 and at pH 2.2. A tertiary amine can accept a hydrogen bond or carry a charge but cannot form a neutral imine, so it is the control; a secondary amine is not. A bond would show as clearly higher uptake on the primary amine only, a C=N band in the infrared spectrum, and HMF that ethanol does not wash out.

## Go or no-go at each milestone

| Milestone | Decision | Why |
| --- | --- | --- |
| Structures | Go | 1,252 of 1,472 entries are usable. Coordinated water has been stripped from many, which leaves their metals bare; those carry a flag. |
| Pore size | Go, with a band | UiO-66 was wrongly rejected at first. 606 entries sit in the uncertain band and pass with a flag. |
| Stability | Go, with care | For the acidic feed 421 of 1,472 entries have no evidence at all, and most calls rest on the class of metal and linker. |
| Contacts and hydrophobicity | Go as a sorting aid, no-go as a prediction | They do not explain the uptake of the frameworks that were measured. |
| Classical simulation | **No-go** | It misses both measured isotherms. |
| UMA | **No-go for uptake** | It misses the same test. Its comparison with DFT is not finished. |
| Simulated competition | **No-go** | It needs a model that passes. The inputs are ready. |
| DFT binding energies | Not run | Inputs for `2015[Zr][fcu]3[ASR]1`, `2020[Zn][nan]3[ASR]1` and `2018[Zr][nan]3[ASR]3` are ready. The three relaxations per framework would take days on this computer. |
| Benchmark | Inconclusive | 4 frameworks are too few to validate a screen. |
| Choosing a MOF for the acidic feed | **No-go** | No framework has the evidence. |
| Laboratory tests on the named frameworks | **Go** | Three measured frameworks and a first tier of 11 untested ones, in the order given at the top. |

## What is `None`, and what would fill it

| Quantity | Why it is `None` | What would produce it |
| --- | --- | --- |
| HMF uptake of every untested framework | No model reproduces the measured isotherms | An isotherm in water; or a model that passes `bin/run.py validate` and `bin/run.py validate zif8` |
| HMF against levulinic and formic acid for every ranked framework | Not published; not simulated for the same reason | One uptake measurement in the full feed; or, once a model passes, the command in `results/competition.json` |
| Selectivity over glucose, fructose and furfural by simulation | As above, and no molecular models of the sugars or of furfural were built | Models for them in `src/hmfscreen/guests.py`, then the same run |
| Relaxed binding energies | Time: three relaxations per framework | The commands in `results/dft.json`, for example for `2015[Zr][fcu]3[ASR]1` |
| Equilibrium constant of HMF with amine groups in water | Not found in the literature. A computed value would first need a test against measured ones | A titration of HMF with the amine linker at the feed's pH, followed by NMR or ultraviolet absorption |
| Capacity over cycles for every ranked framework | Not published | Five uptake and ethanol cycles |
| Uptake rate of HMF on NU-1000 | Not published | Uptake against time in a stirred vessel |
| Water affinity of 133 frameworks | The force field has no parameters for their atoms, mostly rare earths and iodine | A force field that covers them, added in `data/forcefield/` |
| Water affinity of ZIF-93 | No open crystal structure was found; the CSD entry would be needed. | The CSD file, then `bin/run.py zifs` |
| Measured water solubility and octanol-water partition of HMF | No primary measurement was found. The figures in circulation are computed | A shake-flask measurement, or the IUPAC-NIST solubility series |
| Precision of the screen | No published non-performer is in the database | HMF uptake measured on frameworks that the screen rejects |

## Stage by stage: claims, tests and outcomes

| Stage | Claim | How it was tested | Outcome | What was found |
| --- | --- | --- | --- | --- |
| `s0_target` | The HMF structure used downstream is HMF, with a correct envelope. | The PubChem structure was rebuilt and compared; the ring's flatness was compared with its thermal motion | **held** | The identifier matches. The ring is flat to 0.002 Å, against 0.031 Å of thermal motion. |
| `s0b_sources` | Every value marked as printed in a supplied paper stands in that paper as it was copied here. | Every printed number was searched for in its paper's text | **held** | 196 of 196 values found in 12 files. 44 values stand inside figures and could not be checked this way. |
| `s0c_literature` | Factors and uptakes worked out from the papers' numbers follow from those numbers alone. | Factors and fit constants were worked out again and compared with those the papers print | **held** | All 9 that can be checked agree. The BD-11 paper disagrees with itself: its printed factors are 1.4 to 2.6 times those of its own isotherm fit. |
| `s1_sanity` | Structures passing are chemically complete experimental frameworks. | Formula, charge and distances of every entry; NU-1000 against its original crystal structure | **failed** | The database's solvent removal took 24 node oxygens per cell out of NU-1000, and it still passed. 220 other entries were rejected. |
| `s1b_mofchecker` | Structures passing have no overlapping atoms, no impossible valence and no carbon or nitrogen missing a neighbour. | MOFChecker on the entries that pass the pore check | **held** | 1 of 806 failed, and it is not a benchmark framework. |
| `s1c_identity` | Entries grouped as copies are the same framework, whatever file they came from. | Known copies and known different frameworks were compared | **held** | ZIF-8's two entries match, and so do NU-1000's three. UiO-66 and UiO-67 are told apart. |
| `s2_geometry` | The pore-limiting diameter, with a flexibility band, separates frameworks HMF can enter from those it cannot. | Verdicts on frameworks with published HMF uptake; pore sizes computed again with Zeo++ | **failed, then corrected** | UiO-66 was rejected at 4.08 Å against 4.14 Å although it takes up 195 mg/g. It now passes on published evidence that larger molecules get in. 57 of 64 recomputed pore sizes equal the database's. |
| `s3_stability` | Frameworks failing have published evidence of degradation, for themselves or for their metal-linker class, at the pH of the scenario. | Pass rates of the benchmark and the database; published tests of frameworks called stable | **not failed; weak test** | 37% of the database and 2 of 4 benchmark frameworks pass in acid. One call, UiO-66 near pH 7, was wrong at first: the test had been made in phosphate. |
| `s4_channels` | Constructive placement of HMF finds the contacts each framework can really make. | Contacts of the benchmark frameworks | **held, barely** | UiO-66 and ZIF-8 have no specific contact with HMF. Both have room for it, and that alone keeps the claim standing. UiO-66 scored zero until the search for room was lengthened. |
| `s4b_hydrophobicity` | The water Henry coefficient of the dry framework captures the hydrophobicity that ZIF and polymer studies credit for HMF capacity. | Two published series, each from one laboratory | **mixed** | ZIF-8 and ZIF-90 follow the claim. Five aluminium frameworks do not (rank correlation -0.3, p = 0.62). |
| `s5_charges` | Adsorption energies do not depend on the charge scheme by more than the margin the ranking needs. | Water affinity with two charge methods | **failed** | The two differ by a factor of 8 in the median framework and order the frameworks differently (Kendall tau 0.24, 111 compared). The ranking is given with both. |
| `s6a_rigid_guest` | HMF keeps its shape at 298 K, so a few rigid conformers stand in for the molecule. | Energy barriers for turning HMF's single bonds | **failed** | The aldehyde is stiff (52 kJ/mol). The hydroxymethyl group (4) and its hydroxyl (7) turn freely. |
| `s6_force_field` | The classical model reproduces a measured aqueous HMF isotherm. | Modelled against measured isotherm slope, NU-1000 | **failed** | HMF binds 14 times too strong; a factor of 6.5 was allowed. |
| `s6b_second_isotherm` | The model that is judged on NU-1000 also reproduces the measured ZIF-8 isotherm. | The same on ZIF-8 | **failed** | HMF binds 2,000 times too weak; a factor of 25 was allowed. |
| `s6c_ml_isotherms` | The machine-learned potential UMA (uma-s-1p2p1, its MOF task "odac") can take the classical model's place, because it reproduces both measured HMF isotherms. | UMA on the same two isotherms | **failed** | HMF binds 58 times too strong in NU-1000 and 4,200 times too weak in ZIF-8. By the usual recipe it falls inside both limits, but only through a false zero. |
| `s6d_ml_against_dft` | UMA's interaction energies can stand in for PBE-D3(BJ), the method its MOF task was trained on. | UMA against counterpoise-corrected CP2K energies at six geometries, and for a molecule out of reach | **not finished** | By the usual recipe a molecule out of reach is given up to 20 kJ/mol, which fails. |
| `s4_packing` | No framework takes up more HMF than its pore volume could hold as liquid HMF. Random packing shows how much fits at least; it does not predict uptake from water. | Largest published uptake against the pore volume filled with liquid HMF | **failed on one published value** | UiO-67-2AS(10): 1,644 mg/g published, 84 possible. The published value is the likelier error. The other 7 stay below. |
| `s7_competition` | Water and levulinic acid compete with HMF for the pore in the simulation. | Needs a validated model | **not tested** | No mixture was simulated. RASPA accepts the input files. |
| `s7_ph` | HMF/levulinic-acid selectivity rises as pH passes through the levulinic acid pKa on hydrophobicity-driven adsorbents. | The one mixture published on both sides of the acid's pKa | **held on one polymer** | The factor over levulinic acid rises from 2.6 to 73.0. No MOF has been tested. |
| `s8_dft` | Dispersion-corrected periodic DFT gives a binding energy from three relaxed calculations. | Needs three relaxed calculations per framework | **not tested** | Inputs for 3 frameworks are written and checked. Nothing has been relaxed. |
| `s11_reexecution` | Running a stage again on the same inputs gives the same record. | Every stage run again with the same code, settings and data, and compared number by number | **mixed** | 4 of 25 stages and 9,721 values compared. Differences: geometry, 45 of 5,915 values, at most 50%; mofcheck, 2 of 1,269 values, at most 0.12%; geometry reexecute, 450 of 514 values, at most 70%. |
| `s9_benchmark` | The gates keep frameworks with published HMF uptake. | Verdicts on every published HMF adsorber in the database | **failed, then corrected** | UiO-66 was rejected against its own publication, and that was corrected. ZIF-8 and HKUST-1 are still rejected in acid, on evidence that they break down. |
| `s10_report` | Every number in the report comes from a record that matches the present inputs, or from a table copied from a named paper. | The report is built only from records that match their inputs | **held** | Any sentence the records do not support stops the build. |

What would falsify each claim was written down before the stage ran, except where `config/stages.yaml` says otherwise. The wording is in [verification.csv](verification.csv).

## Corrections

27 statements or numbers were found wrong along the way and corrected. Each is listed with what it was, what it is now and what it changed.

- **UiO-66 rejected by the pore gate.** Was: Rejected in both feeds: rigid pore aperture 4.077 Å against the 4.137 Å HMF needs. Now: Passes as a known flexible framework. It takes up 195 mg/g HMF, and published work shows guests wider than its rigid aperture getting in (10.1021/acs.jpcc.6b06148, 10.1021/la3004118). Effect: A wrong exclusion that the benchmark exposed. The cause was a list of flexible frameworks that held only ZIF-8. The abstracts of 441 of the 447 frameworks the pore gate rejected were then searched by the same standard, and no other framework met it. The gate itself was not changed.
- **UiO-66 near neutral pH.** Was: Degrades, on a test in phosphate buffer. Now: Contested. Phosphate attacks zirconium nodes itself, so that test says little about this feed. Effect: Changed after seeing the benchmark. It returns UiO-66 to the neutralised feed's list.
- **Iron(II) frameworks in acid.** Was: Four frameworks with iron(II) nodes were given iron(III)'s acid stability. Now: They follow the rule for low-valent metals and fail in acid. Effect: Removed from the acidic feed's list: 2017[FeCr][hcb]2[ASR]1, 2020[Fe][nan]3[ASR]1, 0000[Fe][nbo]3[ASR]1, 2017[Fe][kag]3[ASR]1.
- **Aluminium carboxylates in acid.** Was: Supported as a class, like zirconium, iron(III) and chromium. Now: Contested. Published tests disagree from one framework to the next at pH 1 to 2. Effect: 15 entries moved from supported to contested.
- **MIL-53(Al) in acid.** Was: Supported, on its own paper (10.1016/j.ijhydene.2013.07.054). Now: Contested. The paper calls it stable in acidic water, but no pH could be found, and its class is contested. Effect: It had headed the untested shortlist for the acidic feed; it now stands in the contested list.
- **One framework, two verdicts.** Was: Copies of a framework in the database were judged one by one, and two copies of ZIF-8 came out differently. Now: Copies are recognised by their bonding, topology and interpenetration, and evidence belongs to the framework. Effect: 1,472 entries are 1,211 frameworks. All counts are given both ways.
- **Packed HMF as a bound on capacity.** Was: Described as a lower bound on what a framework takes up. Now: Wrong. NU-1000 packs 827 mg/g and takes up 240. Packing says how much fits, not how much adsorbs. Effect: Reworded everywhere. It is one of four ranking channels, never a capacity.
- **Hydrophobicity as the strongest handle on HMF uptake.** Was: The brief's starting point, from the ZIF and polymer papers. Now: Contested. Across five aluminium frameworks measured in one laboratory, the more hydrophobic ones do not take up more HMF (10.1021/acsami.6c13523). Effect: It is one of four ranking channels and gates nothing.
- **MIL-53(Al)-TDC's published capacity.** Was: 579.58 mg/g, read as a plateau. Now: It is the uptake at 20 g/L, on a curve still rising. It equals 92 to 117% of the framework's own pore volume filled with liquid HMF, so the last part of the curve cannot be pore filling. The constants printed in the supporting information do not reproduce the plot beside them. Effect: Frameworks are compared at the feed's 5.021 g/L, from the measured points.
- **The brief's 12:1 HMF/levulinic acid selectivity on amino biocarbon.** Was: Read as a selectivity. Now: It is a ratio of uptakes after 20 minutes, with levulinic acid only bounded (below 10 mg/g). At 60 minutes the ratio is 8.9. Per unit of concentration the factor is about 1.2, and formic acid is preferred to HMF (0.34). Effect: The paper's figure is quoted with this reading beside it.
- **Biocarbon over cycles.** Was: 166 to 140 mg/g over four cycles, without a desorption solvent, for a Tris-modified biocarbon. Now: The figures stand in the amino biocarbon paper's own Fig. 5 (10.1016/j.colsurfa.2021.128187): 166, 148, about 140 and about 140 mg/g, regenerated with ethyl acetate. Effect: The solvent is recorded with every cycle figure.
- **Water vapour pressure.** Was: From a secondary source. Now: NIST Chemistry WebBook, Antoine constants. Effect: None on any ranking.
- **CP2K on this computer.** Was: Described as only present in a container that was busy with another calculation. Now: CP2K 2026.1 has been installed directly on this Mac since April. Effect: So PBE-D3(BJ) energies can be run here, and stage 6d compares UMA with them. The first version of the output reader also missed this release's energy line; it was fixed before any energy was read.
- **Usual recipe for UMA interaction energies.** Was: Energy of framework and guest together, minus two separate runs. Now: Energy of the pair, minus the energy of the same atoms with every link between framework and guest cut. Effect: By the usual recipe a molecule 12 to 16 Å from the nearest atom of the database's NU-1000 is repelled by 24 to 27 kJ/mol, because the model picks its internal weights from the composition of the whole system. This was found, and the zero changed, before UMA had been compared with any measurement or with DFT. The fault changes with the framework: +14 kJ/mol for HMF in NU-1000 as measured and -14 to -15 in ZIF-8. Both push UMA's uptake towards the experiment, so the usual recipe lands inside the limits by accident. Results by both recipes are reported.
- **The model of ZIF-90.** Was: Built on the linker ring as published. Its water affinity came out 3.6 to 4.6 times that of ZIF-8. Now: The published ring is out of shape (its carbon-carbon bond is 1.22 Å long, about 1.36 in ZIF-8; 10.1021/ja805222x), so ZIF-90 was also built with ZIF-8's ring. The ratio is then 1.6 to 1.9. Effect: ZIF-90 attracts more water than ZIF-8 with either ring, as its lower HMF uptake suggests. How much more depends on the ring, so only the order is used. A test of the code had failed on this structure and led to the ring.
- **HMF treated as rigid.** Was: Assumed, with three conformers. Now: Turning the aldehyde costs 52 kJ/mol, but turning the hydroxymethyl group costs 4 and its hydroxyl 7, two to three times the thermal energy. The molecule changes shape freely there. Effect: Three rigid conformers stand in for a flexible molecule. The classical model and UMA share this limit, so it does not favour either.
- **UiO-66 without a single HMF contact.** Was: No channel at all, not even room for HMF, from 3,000 random placements. Now: HMF fits, but only about 5 in a million random placements do. In the 125 that fitted (of 24 million) its ring stays at least 6.0 Å from any linker ring and no hydrogen bond comes closer than 3.9 Å, so the zeros for specific contacts are real for the rigid crystal. Effect: The search was lengthened to the packing stage's 1.5 million tries, after seeing the benchmark. No criterion changed, and the ranking does not use this figure. UiO-66 takes up 195 mg/g, so rigid-crystal contacts do not explain its uptake.
- **The classical model on NU-1000.** Was: Too strong by a factor of 6.7: inside the tolerance, but one HMF conformer had not converged (61% error after 98 million insertions). Now: Too strong by a factor of 14 (3,211 against 228 L/kg), outside the tolerance, with every conformer converged to 4% or better by a sampler that also visits the rare tight sites. Effect: An outright failure on both test frameworks. The tolerance rule was not changed; its sampling term shrank with the better sampling.
- **Aqueous affinity of NU-1000 from the database structure.** Was: Henry coefficient 1,820 +/- 4,533 mol/(kg Pa) from 400 RASPA insertions, and 2,101 +/- 3,179 from a repeat. Now: Above 1e10. The rare configurations that bind HMF to bare zirconium had not been sampled, and RASPA's error bar gave no hint of it. Effect: Never reported as a result. It is why insertions now come from a faster kernel, checked against RASPA2 where RASPA2 converges, and why every average carries its effective sample size.
- **The structure of NU-1000 in the database.** Was: Taken as the framework that was measured. Now: Its node has lost the eight terminal oxygens that the original crystal structure (COD 7230579) shows at full occupancy. The zirconium is bare. Effect: The force field is judged on the structure as measured. Any database framework with a bare metal that HMF can reach carries a flag.
- **A statement about the dry-pore model.** Was: Leaving out the pore's water can only make HMF bind too strongly. Now: Wrong. It also leaves out the water that hydrates the exposed face of adsorbed HMF, which makes HMF bind too weakly. The sign of the error is not known in advance. Effect: Corrected in the source before the validation result was recorded. The tolerance was not changed.
- **Units of the model's aqueous slope.** Was: Labelled L/kg while in m3/kg. Now: Converted, with a test that an ideal gas in 1 L of void gives exactly 1 L/kg. Effect: Fixed before any value was used.
- **EQeq charges.** Was: Scrambled, because the tool assumes a column order the database files do not use (correlation with PACMAN 0.35 for ZIF-8). Now: Read from a plain CIF (correlation 0.88). Effect: No scrambled value was used.
- **Stability called by metal-linker class alone.** Was: All low-valent carboxylates called unstable in acid. Now: Papers on individual frameworks override the class (for example JLU-MOF66 and JLU-MOF67, stable at pH 2). Effect: Survivors of the acid gate changed; the class rule applies only where no paper on the framework was found.
- **ZIF-8 scored nothing on every contact channel.** Was: Confinement was computed but not counted as a channel. Now: Counted, as the brief lists it. Effect: Changed after seeing the benchmark. ZIF-8 still makes no pi, hydrogen-bond, amine or metal contact with HMF.
- **Sanity rules.** Was: The first version rejected sound frameworks, among them UiO-type nodes stored without their protons. Now: Those pass with the flag "node protons missing"; undetermined charges pass with a flag. Effect: 220 frameworks still fail, 184 of them on charge balance.
- **Planarity tolerance for the furan ring.** Was: 0.05 Å, quoted from memory. Now: Computed from HMF's own vibrations. Effect: None. The ring is flat to 0.002 Å.

## Where the literature disagrees

- **Aluminium frameworks in acid.** MIL-53(Al)-TDC partly decomposes within a day at pH 1 ([10.1039/c8ta04407d](https://doi.org/10.1039/c8ta04407d), full text), while MIL-53(Al)-BPDC is reported stable from pH 2 ([10.1039/c7nr06019j](https://doi.org/10.1039/c7nr06019j), abstract). The whole class is called contested.
- **Zirconium frameworks near neutral pH.** UiO-66 decomposes in common buffers ([10.1039/d0qi00973c](https://doi.org/10.1039/d0qi00973c), abstract) but kept working for two days in unbuffered water ([10.1038/srep16613](https://doi.org/10.1038/srep16613), full text). It is called contested at pH 7.
- **HKUST-1 in water.** It is reported both as unstable ([10.3390/membranes11030207](https://doi.org/10.3390/membranes11030207), abstract) and as unchanged after 12 hours ([10.1039/d1ra00942g](https://doi.org/10.1039/d1ra00942g), search summary).
- **Hydrophobicity.** The ZIF series supports it as the main cause of HMF uptake, and the aluminium series does not.
- **Amine groups.** The one amine framework with published HMF uptake is reported to hold about ten times what its pores have room for. Whether amines bind HMF by a chemical bond is not settled.
- **Charges of the atoms.** Two accepted methods put the frameworks in a different order of hydrophobicity.

## Limits

- **One feed.** All conclusions are for the composition at the top. More levulinic acid makes the separation harder.
- **Isotherms in plain water.** No ranked framework has been measured in acid or beside the feed's other solutes.
- **Database.** Only the openly released part of CoRE MOF 2024 was screened. Structures that need a CSD licence are missing, among them ZIF-90 and ZIF-93, which were judged on their papers alone.
- **Stability.** 1,003 of 1,472 calls for the acidic feed rest on the class of metal and linker and 421 entries have no evidence. 40 entries were tested themselves.
- **Rigid crystals.** Pores were taken as they are in the crystal. Frameworks that breathe or whose linkers turn can behave differently in water.
- **Rigid HMF.** Three fixed shapes stand in for a molecule whose hydroxymethyl group turns at a cost of only 1.8 times the thermal energy.
- **Papers.** Five of the 11 supplied papers came as supporting information only, so what their main text says about pH, cycles or selectivity may be missing here.

## How to reproduce it

```
.venv/bin/python bin/run.py all                 # runs every stage whose inputs have changed
.venv/bin/python bin/run.py all --force         # runs them all again and compares every number
.venv/bin/python bin/run.py reparse             # reads the kept raw outputs again, runs nothing
.venv/bin/python bin/run.py sources FOLDER      # checks the copied values against the supplied papers
```

`README.md` lists the stages, the tools and what is not included. Every file in `results/` names its command, tool version, input hashes and what would falsify it.

## Sources

Supplied papers: [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017) (full text); [10.1039/c6cc05864g](https://doi.org/10.1039/c6cc05864g) (full text); [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only); [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h) (supporting information only); [10.1021/acssuschemeng.4c09346](https://doi.org/10.1021/acssuschemeng.4c09346) (supporting information only); [10.1016/j.seppur.2022.121756](https://doi.org/10.1016/j.seppur.2022.121756) (full text); [10.1016/j.colsurfa.2021.128187](https://doi.org/10.1016/j.colsurfa.2021.128187) (full text); [10.1021/acsomega.1c01894](https://doi.org/10.1021/acsomega.1c01894) (full text); [10.1002/cssc.201300408](https://doi.org/10.1002/cssc.201300408) (supporting information only); [10.1021/la300932a](https://doi.org/10.1021/la300932a) (supporting information only); [10.1039/c8ta04407d](https://doi.org/10.1039/c8ta04407d) (full text).

Abstracts used for stability and flexibility came from PubMed and OpenAlex; each statement carries the DOI of its paper and says how much of it was read. The database is CoRE MOF 2024. Structures of HMF and the acids came from PubChem.
