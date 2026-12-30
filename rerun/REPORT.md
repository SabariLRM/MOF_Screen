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
- **No uptake or selectivity is predicted by simulation.** The classical model misses the first slope of both measured isotherms it was tested on: HMF binds 14 times too strongly in NU-1000 and 2,000 times too weakly in ZIF-8. The machine-learned model UMA fails the same test (58 times too strongly in NU-1000, 4,200 times too weakly in ZIF-8). With the pores filled, as they were in the experiments, the classical model passes on ZIF-8 and fails on NU-1000, where HMF binds 13 times too strongly.

### What to measure first

1. NU-1000, MIL-53(Al)-BPDC and MIL-53(Al)-TDC in the full feed at pH 2.2: HMF, levulinic acid and formic acid together, then diffraction and dissolved metal after a day in the liquid.
2. The same three at pH 7.0. This would test the effect of pH on a MOF for the first time.
3. At least five uptake and ethanol-regeneration cycles on whichever framework passes.
4. From the untested list, PCN-228 series and Fe-HAF-1. They are the only two in the first tier with a published stability test, on themselves or a sister framework, that covers pH 2.2. PCN-228 series holds its place in the tier in only 25% of the trials.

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
- **UiO-67-2AS(10)** (set aside): Not plausible as pore filling. The material's own pore volume, 0.07 cm³/g, holds about 84 mg/g of liquid HMF, and even the empty parent's 1.34 cm³/g holds about 1,616 mg/g. Something other than filling pores must be taking HMF out of solution: reaction with the amine, deposition outside the pores, or the assay. None of these has been tested, so the number is kept as published and not used to rank anything. Source: [10.1021/acssuschemeng.4c09346](https://doi.org/10.1021/acssuschemeng.4c09346).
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

Tier 1 holds the frameworks that no other matches or beats on all four. There is no order inside a tier, and nothing is weighted, because only two measured frameworks in the database have a comparable uptake. "Stays in tier 1" is the share of trials in which the framework keeps its place. In each trial the values move within their errors. The attraction to water comes from one of three calculations: as published, with another method for the atoms' charges, or with a softer hydrogen on O-H and N-H groups. The contacts are counted either strictly or with small overlaps between atoms allowed.

| Framework | Database entry | HMF that fits, mg/g | Stackable faces, mmol/g | Hydrogen-bond sites, mmol/g | Hydrophobicity | Stays in tier 1 | Stability evidence | Caution | Structure from |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PCN-228 series, nickel porphyrin with biphenyl arms | `2016[NiZr][ftw]3[ASR]1` | 887 | 5.1 | 1.0 | 4.8 | 25% | tested on a sister framework, pH 0 to 12 | The pH 0 to 12 test was made on PCN-230, another member of the series | [10.1021/ja5111317](https://doi.org/10.1021/ja5111317) |
| NU-1500-Fe | `2019[Fe][acs]3[ASR]1` | 616 | 0.0 | 6.9 | 5.1 | 65% | judged by its class | Its abstract reports stability in water for the chromium version only | [10.1021/jacs.8b13710](https://doi.org/10.1021/jacs.8b13710) |
| iron analogue of In-TATAB | `2020[Fe][nuc]3[ASR]1` | 877 | 13.9 | 13.0 | 4.9 | 100% | judged by its class | The paper's abstract describes only the indium framework; this is the second structure from the same paper | [10.1039/C9QM00644C](https://doi.org/10.1039/C9QM00644C) |
| Zr-sod-ZMOF-1 or -2 | `2020[Zr][sod]3[ASR]1` | 1,125 | 0.5 | 1.4 | 5.5 | 100% | judged by its class | none | [10.1021/jacs.0c10007](https://doi.org/10.1021/jacs.0c10007) |
| iron terephthalate with the net of MIL-88B | `2021[Fe][acs]3[ASR]1` | 373 | 6.7 | 17.8 | 5.0 | 65% | judged by its class | MIL-88 frameworks swell and shrink strongly and reversibly with the solvent, so the pore in water may not be the one in this crystal | [10.1039/D1MH01663F](https://doi.org/10.1039/D1MH01663F) |
| Fe-HAF-1 | `2020[Fe][tbo]3[ASR]1` | 781 | 8.7 | 24.6 | 4.3 | 100% | tested itself, pH 1 to 14 | Its charge balance could not be checked. Its crystals are negatively charged above pH 4 | [10.1021/jacs.0c01626](https://doi.org/10.1021/jacs.0c01626) |
| NU-1100 series, porphyrin with biphenyl arms | `2015[Zr][ftw]3[ASR]2` | 925 | 5.1 | 2.3 | 4.1 | 87% | judged by its class | The file lacks hydrogens on its metal node. Stability in water was tested on NU-1103, another member of the series | [10.1021/ja512973b](https://doi.org/10.1021/ja512973b) |
| NU-1100 series, porphyrin with phenylethynylphenyl arms | `2015[Zr][ftw]3[ASR]3` | 1,517 | 8.7 | 0.7 | 3.9 | 100% | judged by its class | The file lacks hydrogens on its metal node. Stability in water was tested on NU-1103, another member of the series | [10.1021/ja512973b](https://doi.org/10.1021/ja512973b) |
| NPF-200 | `2016[Zr][buh]3[ASR]1` | 928 | 12.1 | 1.2 | 2.9 | 95% | judged by its class | The file lacks hydrogens on its metal node | [10.1021/jacs.6b04608](https://doi.org/10.1021/jacs.6b04608) |
| iron framework from an imidazole study | `2017[Fe][fmz]3[ASR]1` | 536 | 11.1 | 7.4 | 5.0 | 66% | judged by its class | Pore inside HMF's size uncertainty band. The file does not say whether this is the parent framework or the one with imidazole bound to its iron | [10.1021/jacs.7b01559](https://doi.org/10.1021/jacs.7b01559) |
| zirconium tetracarboxylate with hydroxyl groups and the net of NU-1000 | `2017[Zr][csq]3[ASR]2` | 893 | 9.5 | 8.0 | -5.2 | 30% | judged by its class | Bare metal within HMF's reach; it carries water in use | [10.1021/jacs.7b09973](https://doi.org/10.1021/jacs.7b09973) |

4 more first-tier frameworks have contested stability in acid: MIL-53(Al) (`2019[Al][bpq]3[ASR]3`), MOF-520 (`2017[Al][fon]3[ASR]1`), MOF-520-BPDC (`2017[Al][skl]3[ASR]2`) and MFM-300 series, aluminium (`2021[Al][nan]3[ASR]23`). For 152 others no stability evidence was found, and 24 could not be packed with any HMF, although 21 of them have room for one molecule if atoms may overlap by up to 0.4 Å. All are listed in [shortlist_A.csv](shortlist_A.csv).

**How far to trust the tiers.** They do not separate the frameworks known to work: NU-1000 falls in tier 2 of 6 and UiO-66 in tier 1 of 6. Leaving out one of the four measures keeps 6 to 9 of the 11 first-tier frameworks. Changing the method for the atoms' charges keeps 7, the softer hydrogen 11, and allowing atoms to overlap by up to 0.4 Å 11.

## Ranking if the feed is neutralised to pH 7

Levulinic and formic acid then carry a charge (99.6% and 99.95% of their molecules), and more frameworks survive. The price is leaving the acid that makes the HMF. The salts are a new risk: formate and levulinate may attack zirconium nodes, and that has not been tested.

**Stability supported**

| Rank | Framework | HMF uptake at 5.02 g/L, mg/g | Stability evidence | Still to be measured | Uptake from |
| --- | --- | --- | --- | --- | --- |
| 1 | MIL-53(Al)-TDC | 270 to 275 | tested itself, water ([10.1039/c8ta04407d](https://doi.org/10.1039/c8ta04407d), full text) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate; HMF capacity over repeated cycles | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |
| 2 | MIL-53(Al)-NDC | 203 to 208 | judged by its class ([10.1039/c8ta04407d](https://doi.org/10.1039/c8ta04407d), full text) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate; HMF capacity over repeated cycles | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |
| 2 | CAU-23(Al) | 201 to 205 | tested itself, water and water vapour ([10.1038/s41467-019-10960-0](https://doi.org/10.1038/s41467-019-10960-0), full text) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate; HMF capacity over repeated cycles | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |
| 2 | NU-1000 | 181 to 244 | tested itself, water ([10.1039/c4cc02401j](https://doi.org/10.1039/c4cc02401j), abstract only) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate; HMF capacity over repeated cycles | [10.1039/c6cc05864g](https://doi.org/10.1039/c6cc05864g) (full text) |
| 5 | MIL-53(Al)-BPDC | 129 to 132 | tested itself, pH 2 to 11 ([10.1039/c7nr06019j](https://doi.org/10.1039/c7nr06019j), abstract only) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate; HMF capacity over repeated cycles | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |
| 6 | MIL-53(Al)-FA | 122 to 125 | tested itself, water vapour ([10.1039/c8dt04688c](https://doi.org/10.1039/c8dt04688c), abstract only) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate; HMF capacity over repeated cycles | [10.1021/acsami.6c13523](https://doi.org/10.1021/acsami.6c13523) (supporting information only) |
| 7 | ZIF-93 | 73 to 98 | tested itself, water ([10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017), full text) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate; HMF capacity over repeated cycles | [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017) (full text) |
| 8 | ZIF-90 | 46 | tested itself, water ([10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017), full text) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate; HMF capacity over repeated cycles | [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017) (full text) |

**Stability contested**

| Rank | Framework | HMF uptake at 5.02 g/L, mg/g | Stability evidence | Still to be measured | Uptake from |
| --- | --- | --- | --- | --- | --- |
| 1 | ZIF-8 | 291 to 399 | tested itself, pH 6.5 ([10.1021/acsomega.5c13152](https://doi.org/10.1021/acsomega.5c13152), full text) | HMF against levulinic acid and formic acid; stability in neutral formate and levulinate | [10.1016/j.ces.2014.07.017](https://doi.org/10.1016/j.ces.2014.07.017) (full text) |

**Measured, but not ranked**

- **MIL-100(Al)** (not comparable): measured only beside three other solutes, with HMF at 20 mg/g at the start. Source: [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h).
- **HKUST-1** (not comparable): measured only beside one other solute, with HMF at 20 mg/g at the start. Source: [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h).
- **UiO-66** (not comparable): measured only beside three other solutes, with HMF at 20 mg/g at the start. Source: [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h).
- **UiO-67-2AS(10)** (set aside): Not plausible as pore filling. The material's own pore volume, 0.07 cm³/g, holds about 84 mg/g of liquid HMF, and even the empty parent's 1.34 cm³/g holds about 1,616 mg/g. Something other than filling pores must be taking HMF out of solution: reaction with the amine, deposition outside the pores, or the assay. None of these has been tested, so the number is kept as published and not used to rank anything. Source: [10.1021/acssuschemeng.4c09346](https://doi.org/10.1021/acssuschemeng.4c09346).
- **MAF-5** (set aside): Takes furfural and almost no HMF: 117 times more furfural per unit concentration. Source: [10.1021/acs.iecr.0c01415](https://doi.org/10.1021/acs.iecr.0c01415).
- **MAF-6** (set aside): Prefers furfural to HMF, 7.6 times per unit concentration. Source: [10.1021/acs.iecr.0c01415](https://doi.org/10.1021/acs.iecr.0c01415).
- **MOF-808** (set aside): Beside any of fructose, formic acid or levulinic acid it takes the other solute, 41 to 58 times over HMF. Uptakes of 245, 155 and 303 mg/g for fructose, formic and levulinic acid were seen only in a search summary. Source: [10.1039/d5ta05030h](https://doi.org/10.1039/d5ta05030h).

Of 106 untested frameworks with supporting evidence, 14 are in the first tier: 11 of those listed for the acidic feed, and MIL-53(Al) (`2019[Al][bpq]3[ASR]3`), Co(bdp) with a fluorinated linker (`2016[Co][pts]3[ASR]3`) and Co(bdp) with a modified linker (`2016[Co][pts]3[ASR]4`). For 443 more, no stability evidence was found. All are in [shortlist_B.csv](shortlist_B.csv).

## What was excluded, and why

| Check | Entries left, acidic feed | Frameworks left | Entries left, neutral feed | Frameworks left |
| --- | --- | --- | --- | --- |
| In the database | 1,472 | 1,211 | 1,472 | 1,211 |
| Structure is complete and its charge balances | 1,252 | 1,013 | 1,252 | 1,013 |
| HMF can enter the pores | 787 | 630 | 787 | 630 |
| No impossible bonds or overlapping atoms | 786 | 629 | 786 | 629 |
| No published breakdown at this pH | 296 | 248 | 768 | 615 |

A framework is excluded at the first check it fails, and every one is listed with its reason in [exclusions_A.csv](exclusions_A.csv) and [exclusions_B.csv](exclusions_B.csv).

- **Pore opening:** HMF's narrowest width is 4.14 Å. Anything narrower is rejected unless published work shows that molecules of HMF's size get in. 606 entries lie between 4.14 and 6.65 Å, where the answer depends on how HMF turns. They pass with a flag ([pore_size_band.csv](pore_size_band.csv)).
- **Acid:** 490 entries fail, 471 of them on evidence for their class of metal and linker and not for the framework itself.
- **Most likely wrong exclusions:** `2022[Nd][sql]2[ASR]1` (4.09 Å), `2016[Fe][hcb]2[ASR]1` (4.10 Å), `2020[Zn][nan]3[ASR]2` (4.12 Å) and `2022[Ce][sql]2[ASR]1` (4.12 Å) miss the pore limit by 0.05 Å or less and are not known to fail in acid. For 22 others the literature reports uptake of a molecule as large as HMF without showing that it went into the pores. UiO-66 was once rejected this way, and wrongly.

## The screen of all supplied crystal files

Everything above rests on the released part of CoRE MOF 2024. A second screen, `bin/run.py screen`, took in every crystal file supplied with this project: 260,971 files in 8 collections, which hold 185,274 different structures. 19,359 pass at pH 2.2 or at pH 7, 138,734 fail, 24,699 need a closer look and 2,482 could not be judged. The passing ones are 12,228 different frameworks. They stand in a recommended order for testing, which is not a prediction of uptake: the measured ones come first, by their uptake, and the rest by structure alone.

| Place | Measured framework | Uptake at the feed, mg/g | pH 2.2 | pH 7 | Crystal used |
| --- | --- | --- | --- | --- | --- |
| 1 | ZIF-8 | 291 to 399 | FAIL | PASS | 2011[Zn][sod]3[ASR]3.cif |
| 2 | NU-1000 | 181 to 244 | PASS | PASS | NU-1000_as_measured.cif |
| 3 | CAU-23(Al) | 201 to 205 | PASS | PASS | ZOVHUQ.cif |
| 4 | MIL-53(Al)-FA | 122 to 125 | PASS | PASS | 2015[Al][bpq]3[ASR]1.cif |
| 5 | ZIF-90 | 46 | FAIL | PASS | YESYON.cif |

Of the frameworks for which no test with HMF was found, 40 are reported as made and as surviving acid like the feed's. The first of them in that order are the most practical ones to try next:

| Place | Framework | Metals | Pore opening, Å | Room for HMF, mg/g | Made in | Survives acid | Tested on |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 50 | Fe-HAF-1 | Fe | 8.9 | 781 | [10.1021/jacs.0c01626](https://doi.org/10.1021/jacs.0c01626) | [10.1021/jacs.0c01626](https://doi.org/10.1021/jacs.0c01626) | this framework |
| 62 | PCN-600(Co) | Fe Co | 25.5 | 1218 | [10.1021/ja507269n](https://doi.org/10.1021/ja507269n) | [10.1021/ja507269n](https://doi.org/10.1021/ja507269n) | this framework |
| 199 | PCN-600(Fe) | Fe | 23.2 | 1159 | [10.1021/ja507269n](https://doi.org/10.1021/ja507269n) | [10.1021/ja507269n](https://doi.org/10.1021/ja507269n) | this framework |
| 251 | SOZHUN | Zr | 11.4 | 461 | [10.1021/jacs.0c00637](https://doi.org/10.1021/jacs.0c00637) | [10.1021/jacs.0c00637](https://doi.org/10.1021/jacs.0c00637) | this framework |
| 564 | ZUKXIP | Zr | 7.8 | 421 | [10.1021/jacs.0c00637](https://doi.org/10.1021/jacs.0c00637) | [10.1021/jacs.0c00637](https://doi.org/10.1021/jacs.0c00637) | this framework |
| 578 | IXASOS | Zr | 13.2 | 704 | [10.1039/d1fd00014d](https://doi.org/10.1039/d1fd00014d) | [10.1039/d1fd00014d](https://doi.org/10.1039/d1fd00014d) | this framework |
| 600 | MIL-101(Cr) | Cr | 14.0 | 829 | [10.1126/science.1116275](https://doi.org/10.1126/science.1116275) | [10.1016/j.micromeso.2015.11.055](https://doi.org/10.1016/j.micromeso.2015.11.055) | this framework |
| 711 | one of PCN-228 to PCN-230 | Zr Ni | 8.7 | 887 | [10.1021/ja5111317](https://doi.org/10.1021/ja5111317) | [10.1021/ja5111317](https://doi.org/10.1021/ja5111317) | a sibling |
| 863 | JOHDIW | Zr | 15.2 | 725 | [10.1021/jacs.9b02294](https://doi.org/10.1021/jacs.9b02294) | [10.1021/jacs.9b02294](https://doi.org/10.1021/jacs.9b02294) | this framework |
| 950 | DIMBOT | Cu Zr | 25.0 | 1049 | [10.1021/jacs.8b11230](https://doi.org/10.1021/jacs.8b11230) | [10.1021/jacs.8b11230](https://doi.org/10.1021/jacs.8b11230) | this framework |

A sibling is another framework of the same series, such as one with another metal or a longer linker.

Its rules differ from those above in a few points, as its brief asks or because a mistake had come to light. An opening up to 1 Å too narrow goes to review instead of being rejected, and a charge that cannot be settled is no reason to fail. Files that lack their ions, or that draw hydrogens in impossible places around a sound framework, go to review too. The charge of a few kinds of linkers, such as porphyrins, is counted anew. Every difference between the two for the CoRE entries is explained one by one. The order, the exclusions with their reasons and the limits of that screen are in [its own report](../results/screen/all/REPORT.md).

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

| Energy model | Framework | Modelled, L/kg | Measured, L/kg | HMF binds | Allowed factor | Passes |
| --- | --- | --- | --- | --- | --- | --- |
| Classical | NU-1000, as measured | 3,200 | 228 | 14 times too strongly | 6.5 | **no** |
| Classical | NU-1000, as the database has it | 3,600 million | 228 | 16 million times too strongly | 6.5 | **no** |
| Classical | ZIF-8 | 0.078 | 155 | 2,000 times too weakly | 25 | **no** |
| Classical, published charges | ZIF-8 | 0.075 | 155 | 2,100 times too weakly | 25 | **no** |
| UMA | NU-1000 | 13,000 | 228 | 58 times too strongly | 7.5 | **no** |
| UMA | ZIF-8 | 0.037 | 155 | 4,200 times too weakly | 30 | **no** |
| UMA, usual recipe | NU-1000 | 52 | 228 | 4.4 times too weakly | 7.5 | **no**, though inside the limit (see below) |
| UMA, usual recipe | ZIF-8 | 12 | 155 | 13 times too weakly | 30 | **no**, though inside the limit (see below) |

### The same test with the pores filled

The slope describes an empty pore. The measured points belong to pores that already hold HMF, about one molecule per cage in ZIF-8 at the lowest concentration measured. So a second test was written down after the slope test had failed and before it was run: at which concentration does the framework hold half of the largest uptake measured? The same force field, charges and hydration energies were used in a grand canonical simulation that counts molecules in and out of the pore ([10.1063/1.1572463](https://doi.org/10.1063/1.1572463)), once from an empty pore and once from a full one. The limit is the combined error of the hydration energy, the reading of the plot and the gap between the two starts.

| Framework | Half uptake, mg/g | Measured at, g/L | Simulated at, g/L | From empty / full pore | HMF binds | Allowed factor | Largest uptake measured / simulated, mg/g | Passes |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ZIF-8 | 233 | 2.2 | 8.6 | 9.5 / 6.8 | 4 times too weakly | 9.2 | 466 / 323 | yes |
| NU-1000 | 115 | 1.2 | 0.092 | 0.1 / 0.075 | 13 times too strongly | 8.4 | 230 / 193 | **no** |

ZIF-8 passes. NU-1000 fails: HMF is held 13 times too strongly even with the pore filled. The model is not validated, so simulated mixtures stay `None`. The simulation code was checked against RASPA2 with formic acid in ZIF-8: 1.31 against 1.31 and 8.59 against 8.65 molecules per cell at 700 K, where both programs settle. The first run of this test, on 29 December, gave no answer, because its walks got stuck on completed cages. The sampling was improved, last by letting hotter copies of the pore, up to 700 K, swap states with each walk. The limits were left alone.

### Is UMA useful here?

UMA is Meta's machine-learned energy model. The supplied weights (`uma-s-1p2p1.pt`) match the published file, sit in `opt/uma/` and run on this Mac's graphics processor. Two tests were fixed before it was tried.

**Test 1, uptake: failed.** UMA took the place of the classical energies in the same isotherm calculation. HMF binds far too strongly in NU-1000 and far too weakly in ZIF-8 (table above). Missed binding sites do not explain it. In ZIF-8, letting HMF settle fully from its best sampled positions gains at most 9 kJ/mol, and 21 would be needed. In NU-1000 it finds stronger sites than were sampled, which only widens the miss. 3 of the 6 averages (three HMF shapes in two frameworks) had not converged, which counts as a failure by itself.

**The usual recipe only looks like a pass.** Interaction energies are normally the energy of the pair minus two separate runs. That puts UMA inside the limits on both frameworks: HMF binds 4.4 times too weakly in NU-1000 and 13 times too weakly in ZIF-8. But the recipe's zero is wrong. With every link between HMF and the framework cut, it still gives +14 kJ/mol in NU-1000 and -15 to -14 in ZIF-8, where the answer must be zero. UMA binds too strongly in the first and too weakly in the second, so both errors happen to push it towards the experiment. A molecule placed at least 12 Å from any atom of NU-1000 shows the same fault: +12 to +20 kJ/mol for HMF, levulinic acid and water. The zero used here is the same set of atoms with those links cut. It was chosen before any comparison with experiment.

**Test 2, energies against DFT: passed.** The guest was relaxed by UMA in a rigid framework, and its interaction energy was then computed by CP2K at that same geometry (PBE-D3(BJ), corrected for basis-set overlap). All values are in kJ/mol; more negative means stronger binding.

| Framework and guest | DFT | UMA | Classical | UMA, usual recipe |
| --- | --- | --- | --- | --- |
| ZIF-8 HMF | -79 | -72 | -71 | -87 |
| ZIF-8 levulinic acid | -69 | -63 | -67 | -69 |
| ZIF-8 water | -26 | -25 | -15 | -13 |
| UiO-66 HMF | -97 | -89 | -81 | -82 |
| UiO-66 levulinic acid | -85 | -85 | -98 | -84 |
| UiO-66 water | -45 | -42 | 171 | -30 |

The root-mean-square difference from DFT is 5.2 kJ/mol for UMA, 89.1 for the classical model and 10.9 for UMA by the usual recipe. The limit was 5.7 kJ/mol, which is a factor of ten in uptake. These are energies at one geometry each. They are not binding energies, which need three relaxed structures, and they hold no water.

**How firm is that?** Dispersion makes up 41 to 96% of the attraction, so the DFT values lean on the empirical D3(BJ) term. The correction for basis-set overlap takes off 3 to 10 kJ/mol. Without that correction UMA would differ by 11.9 kJ/mol and miss the limit, so the verdict depends on it. The correction was planned before the runs and is the usual one for energies of this kind.

**The classical model fails on one hydrogen bond.** In UiO-66, water's oxygen sits 1.89 Å from the hydrogen of a hydroxyl group, a normal distance for such a bond. The classical model gives +171 kJ/mol there, because its published parameter table treats every hydrogen alike and so keeps water away from hydroxyl groups. With DREIDING's own type for hydrogen on oxygen and nitrogen it gives -13, and the root-mean-square difference over all six geometries goes from 89.1 to 15.5 kJ/mol. This was worked out after the comparison, so it explains the result and does not replace it. It does not explain the failed uptake test: ZIF-8 has no such groups, and the model fails there too. The computed attraction to water has the same fault, so the ranking counts the softer hydrogen as an error.

**Verdict.** UMA cannot predict uptake here. Its energies at the six geometries do agree with DFT within the limit, at a small part of the cost, so it can prepare DFT runs. Whether its geometries agree was not tested. Nothing from UMA enters the ranking. UMA and the classical model were built in unrelated ways, yet both bind HMF too strongly in NU-1000 and too weakly in ZIF-8, and they lie closer to each other (factors of 4.2 and 2.1) than to the experiment. That suggests the fault lies in what they share: a rigid, dry, nearly empty pore. An error in HMF's computed hydration energy cannot be the whole reason, because it would move both frameworks the same way. The test with filled pores does not settle it: the classical model passes on ZIF-8 and fails on NU-1000. The rest stays a guess, because moving linkers and water in the pore have not been tried.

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
- **Stability gate.** In the acidic feed 38% of the database passes it and 2 of 4 benchmark frameworks do. The numbers are too small to show a difference.
- The benchmark with DOIs, conditions and fitted constants: [benchmark.csv](benchmark.csv).

## What holds HMF in the pores?

HMF was placed against every ring, donor, acceptor and metal of each framework. A contact was counted only if no other two atoms came closer than their van der Waals radii. The number in brackets allows overlaps of up to 0.4 Å, the overlap from which checks of protein structures count a clash ([10.1006/jmbi.1998.2400](https://doi.org/10.1006/jmbi.1998.2400), abstract from PubMed).

| Framework | Published HMF uptake, mg/g | Ring faces HMF can stack on | Donors it reaches | Acceptors it reaches | Random placements that fit | HMF surface covered |
| --- | --- | --- | --- | --- | --- | --- |
| NU-1000 | 181 to 244 at 5.02 g/L | 35 (84) of 96 | 0 (0) of 0 | 24 (40) of 48 | 1 in 3 | 6% |
| ZIF-8 | 291 to 399 at 5.02 g/L | 0 (0) of 24 | 0 (0) of 0 | 0 (0) of 0 | 1 in 58 | 55% |
| UiO-66 | 195, beside three other solutes | 0 (4) of 12 | 0 (2) of 4 | 0 (16) of 24 | 1 in 152,200 | 91% |
| HKUST-1 | 148 to 243, beside one other solute | 8 (8) of 16 | 0 (0) of 0 | 48 (48) of 48 | 1 in 30 | 40% |

The search's other settings matter little: changing them one at a time changed a yes-or-no contact in at most 2 of the 21 frameworks tried.

- **These contacts do not explain uptake.** ZIF-8 takes up more HMF than NU-1000 and offers it none of them, even with overlaps allowed. UiO-66 offers none under the strict rule and several with small overlaps. The rigid pore openings of both are narrower than HMF; published work shows such molecules getting in because the linkers move, which a rigid crystal does not show.
- **The search has two blind spots,** which showed when UMA relaxed HMF in the same rigid crystals. The strict rule misses contacts under slight strain: in UiO-66, HMF's hydroxyl oxygen accepts a hydrogen bond from the metal node (2.37 Å, 171°), with other atoms up to 0.23 Å inside their radii. And it does not look for an O-H group that points at the face of a ring. In ZIF-8, HMF, levulinic acid and water all do that, 2.4 to 2.5 Å from the ring's centre, so that contact does not tell them apart. These are computed structures, not observations. DFT finds HMF strongly bound at both positions (-97 kJ/mol in UiO-66, -79 in ZIF-8).
- **A zero therefore means that nothing fits without strain,** not that there is no contact. With overlaps allowed, the frameworks without any of these contacts fall from 231 to 69 of 806. The strict count was fixed before any result was known, so it still forms the tiers; the other one is counted as an error.
- **Hydrophobicity is contested.** The more hydrophobic ZIF-8 takes up more HMF than ZIF-90, and the computed water affinity has the same order (ZIF-90 1.6 to 4.1 times higher, depending on how its distorted crystal structure is repaired). Across five aluminium frameworks from one laboratory there is no such trend (rank correlation -0.3, p = 0.62). It is one of the four measures behind the tiers and excludes nothing.
- **Amines.** Of 806 frameworks checked, 21 carry primary amines, 20 secondary and 44 tertiary. HMF's aldehyde carbon can reach the nitrogen in 9, 9 and 0 of them.

### Does HMF form a bond with amine groups?

This is not assumed either way. HMF and amino acids form Schiff bases reversibly in heated model mixtures, with secondary amines as well as primary ones ([10.1021/jf200735c](https://doi.org/10.1021/jf200735c), abstract from PubMed). No equilibrium constant in water was found, so it stays `None`. Without it, a reaction barrier would say nothing about how much HMF is bound. In the acidic feed most amine groups carry a proton, which works against the bond.

**The test that would decide it** (designed here, not run; it needs a laboratory): take one framework with primary, with tertiary and with no amine groups, and measure HMF uptake on each at pH 7 and at pH 2.2. A tertiary amine can accept a hydrogen bond or carry a charge but cannot form a neutral imine, so it is the control; a secondary amine is not. A bond would show as clearly higher uptake on the primary amine only, a C=N band in the infrared spectrum, and HMF that ethanol does not wash out.

## Go or no-go at each milestone

| Milestone | Decision | Why |
| --- | --- | --- |
| Structures | Go | 1,252 of 1,472 entries are usable. Coordinated water has been stripped from many, which leaves their metals bare; those carry a flag. |
| Pore size | Go, with a band | UiO-66 was wrongly rejected at first. 606 entries sit in the uncertain band and pass with a flag. |
| Stability | Go, with care | For the acidic feed 452 of 1,472 entries have no evidence at all, and most calls rest on the class of metal and linker. |
| Contacts and hydrophobicity | Go as a sorting aid, no-go as a prediction | They do not explain the uptake of the frameworks that were measured. |
| Classical simulation | **No-go** | It misses the first slope of both measured isotherms. With the pores filled, as they were in the experiments, the classical model passes on ZIF-8 and fails on NU-1000, where HMF binds 13 times too strongly. |
| UMA | **No-go for uptake** | It misses the same test. Its energies differ from DFT by 5.2 kJ/mol (root mean square); the limit is 5.7. |
| Simulated competition | **No-go** | It needs a model that passes. The inputs are ready. |
| DFT binding energies | Not run | Inputs for `2015[Zr][fcu]3[ASR]1`, `2020[Zn][nan]3[ASR]1` and `2018[Zr][nan]3[ASR]3` are ready. The three relaxations per framework would take days on this computer. |
| Benchmark | Inconclusive | 4 frameworks are too few to validate a screen. |
| Choosing a MOF for the acidic feed | **No-go** | No framework has the evidence. |
| Laboratory tests on the named frameworks | **Go** | Three measured frameworks and a first tier of 11 untested ones, in the order given at the top. |

## What is `None`, and what would fill it

| Quantity | Why it is `None` | What would produce it |
| --- | --- | --- |
| HMF uptake of every untested framework | No model reproduces the measured isotherms from the empty to the filled pore | An isotherm in water; or a model that passes `bin/run.py validate`, `bin/run.py validate zif8` and `bin/run.py filled` |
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
| `s3_stability` | Frameworks failing have published evidence of degradation, for themselves or for their metal-linker class, at the pH of the scenario. | Pass rates of the benchmark and the database; published tests of frameworks called stable | **not failed; weak test** | 38% of the database and 2 of 4 benchmark frameworks pass in acid. One call, UiO-66 near pH 7, was wrong at first: the test had been made in phosphate. |
| `s4_channels` | Constructive placement of HMF finds the contacts each framework can really make. | Contacts of the benchmark frameworks, and HMF relaxed by UMA in two of them | **not failed as written, but incomplete** | Under the strict rule UiO-66 and ZIF-8 have no specific contact with HMF. Both have room for it, and only that keeps the claim from failing. But UMA's relaxed structures show a hydrogen bond in UiO-66 and an O-H group pointing at a ring in ZIF-8, and the search finds neither. UiO-66 also scored zero for room until the search was lengthened. |
| `s4b_hydrophobicity` | The water Henry coefficient of the dry framework captures the hydrophobicity that ZIF and polymer studies credit for HMF capacity. | Two published series, each from one laboratory | **mixed** | ZIF-8 and ZIF-90 follow the claim. Five aluminium frameworks do not (rank correlation -0.3, p = 0.62). |
| `s5_charges` | Adsorption energies do not depend on the charge scheme by more than the margin the ranking needs. | Water affinity with two charge methods | **failed** | The two differ by a factor of 11 in the median framework and order the frameworks differently (Kendall tau 0.22, 114 compared). The ranking is given with both. |
| `s6a_rigid_guest` | HMF keeps its shape at 298 K, so a few rigid conformers stand in for the molecule. | Energy barriers for turning HMF's single bonds | **failed** | The aldehyde is stiff (52 kJ/mol). The hydroxymethyl group (4) and its hydroxyl (7) turn freely. |
| `s6_force_field` | The classical model reproduces a measured aqueous HMF isotherm. | Modelled against measured isotherm slope, NU-1000 | **failed** | HMF binds 14 times too strongly; a factor of 6.5 was allowed. |
| `s6b_second_isotherm` | The model that is judged on NU-1000 also reproduces the measured ZIF-8 isotherm. | The same on ZIF-8 | **failed** | HMF binds 2,000 times too weakly; a factor of 25 was allowed. |
| `s6e_filled_pores` | With the pores as full as they were in the experiments, the classical model reproduces the measured HMF isotherms of ZIF-8 and NU-1000. | Grand canonical simulation of both frameworks from an empty and from a full pore, against the concentration at half of the largest measured uptake | **failed** | ZIF-8: half uptake at 8.6 g/L, measured at 2.2; a factor of 9.2 was allowed. NU-1000: half uptake at 0.092 g/L, measured at 1.2; a factor of 8.4 was allowed. |
| `s6c_ml_isotherms` | The machine-learned potential UMA (uma-s-1p2p1, its MOF task "odac") can take the classical model's place, because it reproduces both measured HMF isotherms. | UMA on the same two isotherms | **failed** | HMF binds 58 times too strongly in NU-1000 and 4,200 times too weakly in ZIF-8. By the usual recipe it falls inside both limits, but only through a false zero. |
| `s6d_ml_against_dft` | UMA's interaction energies can stand in for PBE-D3(BJ), the method its MOF task was trained on. | UMA against counterpoise-corrected CP2K energies at six geometries, and for a molecule out of reach | **held** | Root-mean-square difference 5.2 kJ/mol (classical model 89.1); the limit is 5.7. By the usual recipe the difference is 10.9 kJ/mol and a molecule out of reach is given up to 20 kJ/mol, which fails. |
| `s4_packing` | No framework takes up more HMF than its pore volume could hold as liquid HMF. Random packing shows how much fits at least; it does not predict uptake from water. | Largest published uptake against the pore volume filled with liquid HMF | **failed on one published value** | UiO-67-2AS(10): 1,644 mg/g published, 84 possible. The published value is the likelier error. The other 7 stay below. |
| `s7_competition` | Water and levulinic acid compete with HMF for the pore in the simulation. | Needs a validated model | **not tested** | No mixture was simulated. RASPA accepts the input files. |
| `s7_ph` | HMF/levulinic-acid selectivity rises as pH passes through the levulinic acid pKa on hydrophobicity-driven adsorbents. | The one mixture published on both sides of the acid's pKa | **held on one polymer** | The factor over levulinic acid rises from 2.6 to 73.0. No MOF has been tested. |
| `s8_dft` | Dispersion-corrected periodic DFT gives a binding energy from three relaxed calculations. | Needs three relaxed calculations per framework | **not tested** | Inputs for 3 frameworks are written and checked. Nothing has been relaxed. |
| `s11_reexecution` | Running a stage again on the same inputs gives the same record. | Every stage run again with the same code, settings and data, and compared number by number | **mixed** | 9 of 26 stages and 38,610 values compared. Differences: ml isotherms, 93 of 163 values, at most 34%. |
| `s9_benchmark` | The gates keep frameworks with published HMF uptake. | Verdicts on every published HMF adsorber in the database | **failed, then corrected** | UiO-66 was rejected against its own publication, and that was corrected. ZIF-8 and HKUST-1 are still rejected in acid, on evidence that they break down. |
| `s10_report` | Every number in the report comes from a record that matches the present inputs, or from a table copied from a named paper. | The report is built only from records that match their inputs | **held** | Any sentence the records do not support stops the build. |

What would falsify each claim was written down before the stage ran, except where `config/stages.yaml` says otherwise. The wording is in [verification.csv](verification.csv).

## Corrections

64 statements or numbers were found wrong along the way and corrected. Each is listed with what it was, what it is now and what it changed.

- **Two hydrogens instead of one on some benzene rings.** Was: Where a file has no hydrogens, the cleaning adds those on carbon from the geometry. It takes a carbon with bonds longer than 1.44 Å for a saturated one and gives it two. In a few files benzene rings are drawn that long. Now: The rule is unchanged, because its error decides nothing. The 30 structures concerned were checked again with one hydrogen for each such carbon. The 14 that get past check B keep their verdicts, and the 16 that stop there keep the fault that stops them. The only framework that was doubled by it, MIL-100(Fe), is joined by hand. Effect: No verdict changes. MIL-100(Fe) no longer stands in the ranking twice, at ranks 189 and 435.
- **Iron(III) carboxylates near pH 7.** Was: MIL-100(Fe) and MIL-53(Fe) passed at pH 7 with unknown stability, because their class usually survives there. Now: Held at pH 7 and room temperature both collapse to an iron oxide hydroxide (10.1016/j.micromeso.2015.07.037, abstract). MIL-100(Fe) lasts for weeks only in the acid that it makes itself, pH 3.2 (10.1016/j.eti.2026.104987, abstract). Effect: Both fail at pH 7 and stay in the ranking for pH 2.2 with unknown stability.
- **Dried crystals that stood for a framework although the complete one passes too.** Was: Several collections supply a crystal twice, with the water on its metals and without it. The complete file was marked as doubtful as well, as soon as any other file of the crystal held water, and then the order of the collections decided. It put the dried file first. Now: A file is doubtful for this reason only if another one has more ligands on its metals. If two files are equally good, the one with more water on its metals stands for the framework. Effect: 309 frameworks of the screen of all supplied files are now represented by another file, 16 of them among the first 100. Their room for HMF, water affinity and rank were calculated again.
- **A framework's class read from one file at a time.** Was: Whether the class of metal and linker breaks down in acid was decided from the bonds in each single file. A hydrogen drawn on a carboxylate hid it, a potassium ion or a complex in the pores counted as a part of the framework, and a node with iron in two states counted as one of divalent iron. Now: All files of a framework decide together, metals that the framework does not need are left out, and nodes of mixed valence belong to no class. The class rules themselves are the same. Effect: At pH 2.2, 134 structures no longer fail and 51 now do. At pH 7, 10 more fail. One file each of Co-MOF-74 and Ni-MOF-74 and two of the chromium analogue of HKUST-1 had escaped the rule that the other files of these frameworks fail by. Seven frameworks with MOF-5's cluster leave the ranking of the screen of all supplied files.
- **Crystals that stood in the ranking twice under two names.** Was: A file from a paper's supplement and the CSD entry made from it counted as two frameworks if one of them lacked hydrogens. Crystals that only long bonds hold together counted once with and once without their water. Now: Files whose lattices agree number for number are versions of one compound, and so are crystals without a bond graph that share their name and heavy elements. Effect: 50 rows fewer in the ranking of the screen of all supplied files. The first of them stood at rank 418.
- **MIL-53(Al) and CAU-13(Al) counted as one framework.** Was: Files of one compound were joined whenever their elements and net agreed. SABVUN01, a file of MIL-53(Al), gives the benzene rings the hydrogens of cyclohexane rings, which made it look like CAU-13(Al). Now: Two versions stay apart if other crystals show each of them alone in a sound and complete file. Effect: Both have a row of their own. The new rule also separates one pair of dicyanamide compounds.
- **Warnings that named a file of another crystal.** Was: The warning that another file still holds a ligand compared the first six letters of the file names. Files named after an article can share them with a different paper. Now: It compares the full name of the compound. Effect: 240 of 3,861 such warnings named a file of another crystal. They had also counted as a doubt when one of several files was chosen.
- **UiO-67 listed as proven in acid.** Was: The entry for acid rests on how its class behaves. The new screen took it for a test of the framework itself. Now: Evidence from the class is only a pointer there, and the framework is unknown in acid. Effect: One framework fewer among those published as surviving in acid like the feed's. The original pipeline marks such entries as judged by their class and keeps them.
- **Warnings built from outdated facts.** Was: The columns with warnings and with the likely surface charge were filled from the first cleaning of a file. What later stages had corrected did not reach them: the charge balance, metals with an empty site, solvent bound to metals. Now: They are built from the same corrected facts as the checks. Effect: In the ranking of 12,286 frameworks 1,695 gained a warning about a bare metal and 459 lost one, 791 gained a note on their charge and 171 lost one, 182 now name the solvent on their metals, and 1,659 got another surface class. Verdicts and places never depended on these columns.
- **More files that lack their ions.** Was: A file without ions passed if nobody had called it charged, or if its formula could be balanced by hydrogens that might be missing. Now: A formula is balanced by missing hydrogens only where the atoms have room for them. The papers' abstracts, the names given by the CSD MOF Collection and the other crystals of the framework count as well. That hydrogens may be missing no longer weakens a collection's word that a file is charged. Effect: 272 structures move from pass to review, 179 of them had stood in the ranking, among them PCN-137, a manganese-chromium oxalate, three frameworks of the M-BTT series and a manganese TCNQ framework.
- **Frameworks that passed only because their ions had been taken out.** Was: A file whose collection had removed the ions that balance its framework could pass every check. Now: Such a file goes to review. The file of the same crystal that kept its ions is judged by itself. Effect: In the screen of all supplied files 4,325 structures move from pass to review, and 15,781 instead of 18,185 frameworks pass. For 2,488 of these files the complete one is there too: 1,362 of the complete files fail, 773 pass, 348 are in review and 5 could not be assessed.
- **Pores between parts of a crystal that nothing holds apart.** Was: A file in which chains, layers or cages lie apart with nothing between them could pass every check. Now: Such a file goes to review. Its parts must come within van der Waals contact of each other in three directions, with 1.04 Å to spare for hydrogens that the file may lack. Effect: In the screen of all supplied files 3,511 structures move from pass to review. With the next point, 13,800 instead of 15,781 frameworks pass. Of the 66 passing chain and layer compounds lighter than 0.4 g/cm³, 65 were such files.
- **Files that hold only part of their crystal.** Was: A file from which an interpenetrating net, a ring or a cluster had been dropped looked more open than its crystal and could pass. Now: Files of one crystal are compared with each other, and those of the frameworks that rank high also with the Crystallography Open Database. One that holds clearly fewer metal atoms per volume goes to review. Effect: 81 structures move from pass to review. For 122 of the first 400 frameworks no second collection confirms the file. The database had the crystal of 25 of them: 24 files are complete, and one, TETZEZ, holds one of three interpenetrating nets.
- **Hypothetical frameworks labelled as made.** Was: Any CIF whose name led to a paper counted as reported and made. Now: Papers that only compute structures, and retracted ones, no longer count as proof. Two retracted papers and 12 computational ones were found among the titles and abstracts of 5,961 papers. Effect: In the screen of all supplied files 60 files are now called hypothetical and 166 no longer claim a synthesis. Three hypothetical frameworks stood among the first twelve of a preliminary order. The label is no gate, so no verdict changed.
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
- **UiO-66 without a single HMF contact.** Was: No channel at all, not even room for HMF, from 3,000 random placements. Now: HMF fits, but only about 5 in a million random placements do. No specific contact fits under the strict rule, which lets no two atoms overlap. The next entry says what that zero is worth. Effect: The search was lengthened to the packing stage's 1.5 million tries, after seeing the benchmark. No criterion changed, and the ranking does not use this figure.
- **Zeros in the contact search.** Was: Read as proof that the rigid crystals of UiO-66 and ZIF-8 offer HMF no specific contact. Now: They mean that none fits with every pair of atoms outside its van der Waals radii. UMA's relaxed structures show a hydrogen bond from UiO-66's metal node to HMF's hydroxyl oxygen (2.37 Å, 171 degrees). In ZIF-8 they show HMF's O-H group pointing at the linker's ring, a contact the search does not look for. Effect: A second pass allows overlaps of up to 0.4 Å and is given beside the strict one. The strict counts still form the tiers, because loosening the rule after seeing the benchmark would favour UiO-66. The difference counts as an error in the share of trials in which a framework stays in the first tier.
- **Water beside O-H and N-H groups in the classical model.** Was: One kind of hydrogen for every framework atom, as in the published parameter table, and no error counted for it. Now: The table keeps water too far from such groups: it puts water at a hydroxyl group of UiO-66 at +171 kJ/mol, where UMA finds a hydrogen bond. Water affinity is now computed a second time, with DREIDING's own hydrogen on O-H and N-H groups. Effect: The published table still forms the tiers. The difference counts as an error in the share of trials in which a framework stays in the first tier.
- **The classical model on NU-1000.** Was: Too strong by a factor of 6.7: inside the tolerance, but one HMF conformer had not converged (61% error after 98 million insertions). Now: Too strong by a factor of 14 (3,211 against 228 L/kg), outside the tolerance, with every conformer converged to 4% or better by a sampler that also visits the rare tight sites. Effect: An outright failure on both test frameworks. The tolerance rule was not changed; its sampling term shrank with the better sampling.
- **Aqueous affinity of NU-1000 from the database structure.** Was: Henry coefficient 1,820 +/- 4,533 mol/(kg Pa) from 400 RASPA insertions, and 2,101 +/- 3,179 from a repeat. Now: Above 1e10. The rare configurations that bind HMF to bare zirconium had not been sampled, and RASPA's error bar gave no hint of it. Effect: Never reported as a result. It is why insertions now come from a faster kernel, checked against RASPA2 where RASPA2 converges, and why every average carries its effective sample size.
- **The structure of NU-1000 in the database.** Was: Taken as the framework that was measured. Now: Its node has lost the eight terminal oxygens that the original crystal structure (COD 7230579) shows at full occupancy. The zirconium is bare. Effect: The force field is judged on the structure as measured. Any database framework with a bare metal that HMF can reach carries a flag.
- **A statement about the dry-pore model.** Was: Leaving out the pore's water can only make HMF bind too strongly. Now: Wrong. It also leaves out the water that hydrates the exposed face of adsorbed HMF, which makes HMF bind too weakly. The sign of the error is not known in advance. Effect: Corrected in the source before the validation result was recorded. The tolerance was not changed.
- **Units of the model's aqueous slope.** Was: Labelled L/kg while in m3/kg. Now: Converted, with a test that an ideal gas in 1 L of void gives exactly 1 L/kg. Effect: Fixed before any value was used.
- **EQeq charges.** Was: Scrambled, because the tool assumes a column order the database files do not use (correlation with PACMAN 0.35 for ZIF-8). Now: Read from a plain CIF (correlation 0.88). Effect: No scrambled value was used.
- **Stability called by metal-linker class alone.** Was: All low-valent carboxylates called unstable in acid. Now: Papers on individual frameworks override the class (for example JLU-MOF66 and JLU-MOF67, stable at pH 2). Effect: Survivors of the acid gate changed; the class rule applies only where no paper on the framework was found.
- **ZIF-8 scored nothing on every contact channel.** Was: Confinement was computed but not counted as a channel. Now: Counted, as the brief lists it. Effect: Changed after seeing the benchmark. ZIF-8 still makes none of the pi, hydrogen-bond, amine and metal contacts that the search looks for.
- **Sanity rules.** Was: The first version rejected sound frameworks, among them UiO-type nodes stored without their protons. Now: Those pass with the flag "node protons missing"; undetermined charges pass with a flag. Effect: 220 frameworks still fail, 184 of them on charge balance.
- **Planarity tolerance for the furan ring.** Was: 0.05 Å, quoted from memory. Now: Computed from HMF's own vibrations. Effect: None. The ring is flat to 0.002 Å.
- **An isotherm figure in the ZIF paper.** Was: Overlooked. The paper was read as giving only Langmuir constants, so the ZIFs' uptakes at the feed rested on those. Now: Fig. 3a of 10.1016/j.ces.2014.07.017 plots all three isotherms. Its points were read from the figure's image, and they reproduce the printed largest uptakes to within 4 mg/g. Effect: ZIF-93 at the feed's concentration goes from 73 to between 73 and 98 mg/g. ZIF-8 and ZIF-90 keep their values. No gate and no tier rests on it. The figure also shows that ZIF-8 already holds about one HMF per cage at the lowest concentration measured, which matters for the next entry.
- **What the slope test compares.** Was: Described as a test of the classical model and of UMA against two measured isotherms. Now: Both models are asked for the affinity of an empty pore, while the measured points belong to pores that are partly full already: ZIF-8's lowest one is 91 mg/g at 1.2 g/L. From there to 2.5 g/L the uptake triples, so the first molecules help the next ones in, and an empty pore says little about a filled one. Effect: The tests and their verdicts stand, as written down before they were run. A further test with filled pores was written down before its own run (stage s6e_filled_pores) and is reported beside them.
- **Small anions in the original charge balance.** Was: Thiocyanate, dicyanamide and similar anions counted as neutral, and sulfur on a carbon taken as neutral or charged from its bonds alone. Now: The screen command for all datasets counts these anions as charged, and leaves the charge undetermined where sulfur's cannot be read from the bonds. Effect: Two entries rejected here have formulas that balance: 2016[Co][sql]2[ASR]2 and 2014[Co][nan]2[ASR]2. The original screen was left as it was, and every entry that the two judge differently is listed with its reason in results/screen/all/validation/core2024_differences.csv.
- **Open metal sites counted by the original pipeline.** Was: 166 of 806 frameworks have a metal with a free place that HMF can reach. Now: 175 of 806. The first search tried only 120 directions around each metal and missed 846 of 2,875 open metals (in HKUST-1 it found 7 of 12). A fine search finds 17 more frameworks and drops 8. Effect: No verdict, tier or place depends on this count, so the original records were left as they are. The new screen of the supplied files uses the fine search.
- **Water stability of about a dozen frameworks.** Was: Stability unknown, although the abstract of their own paper says that they survive in water or acid. Now: Twelve papers were added to the stability evidence, each with its DOI and conditions. They had been missed in the first reading of the abstracts. Effect: Their frameworks change from unknown to supported at the pH that was tested. None had been rejected.
- **Polymorphs counted as one framework by the new screen.** Was: The pilot and the first pass over the supplied files gave two frameworks the same identity when they have the same bonds but another net, such as NU-1000 and NU-901 or the two zinc ethylimidazolates MAF-5 and MAF-6. Now: The way in which metals and linkers close into a net is worked out from the file and is part of the identity. In the 694 pairs of CoRE entries with the same bonds and a named topology it agrees with the database every time. Effect: The original pipeline was not affected, because it used the database's topology names. Pore sizes, fits and properties were computed for each structure and stay valid. Which evidence a structure inherits and which rows the ranking has were worked out again.
- **Isotherms simulated with filled pores.** Was: In NU-1000 walks started from an empty and from a full pore drifted by 2 to 4 units of ln odds, more than the difference the test looks for. Now: Seven hotter copies of the pore, up to 700 K, walk beside each one and swap states with it. The two starts then agree within 0.4 units in the window that was tried. Effect: Only the sampling changed. The limits of the test were written down before the first run and were not touched.
- **Frameworks with MOF-5's zinc cluster, near neutral pH.** Was: Stability unknown, so they passed at pH 7, and very open ones such as MOF-5's larger relatives could have ranked high. Now: Rejected as a class. In a comparison in water every zinc framework tested decomposed on extended exposure (10.1021/la103234u, abstract), and MOF-5 and MOF-177 break down in humid air (10.1021/acs.langmuir.5b00833 and 10.1021/la702466d, abstracts). Effect: 15 entries of CoRE MOF 2024 and 166 of the 18,496 frameworks that had passed the screen of all supplied files. In acid they had failed before. A framework whose own paper shows that it survives in water keeps its place. Later the cluster was also found beside linkers whose charge cannot be told, which rejects 32 more structures.
- **Ions taken for neutral molecules by the new screen.** Was: Some ions were removed from the pores as if they were neutral guests: guanidinium, amidinium and picrate, whose charge the valence rules misread, sulfonates and phosphonium ions in copper and silver frameworks, whose metals could balance the formula without them, and ions that a file draws in two overlapping positions. Now: Files in which a removed molecule has an odd number of electrons, too many hydrogens, no neutral form or a sulfonate group are cleaned a second time with stricter rules. An ion stays, and an unclear molecule stays unless the rest of the formula balances without it. Effect: 917 of the 252,665 distinct files got the second look, and 700 of them now hold something in their pores. The mistake was found before the full run had finished, and every verdict was worked out again.
- **Charged frameworks without their ions.** Was: Passed if the formula did not show the charge, although the CSD MOF Collection names the file as a charged framework. Now: Such a file goes to review if no ion is found in it, because the ions would narrow the pores. Effect: 275 structures moved from PASS to REVIEW. Later the other files of such a crystal that hold no ions followed, 155 more. A framework that the collection calls uncharged in another crystal, such as HKUST-1, stays.
- **Water's affinity for a fifth of the frameworks.** Was: 2,882 of 13,677 passing frameworks had no settled value after 1.6 million placements of a water molecule, and the order counted them as the least water-repellent. Now: A third step places half of the molecules around the strong sites and corrects for that. It settled all 84 such frameworks that were tried first. Effect: Only the order in the new screen's ranking changes, no verdict. The original pipeline keeps its own values. For NU-1000's database crystal it has a Henry coefficient of 1.4e5 mol/kg/Pa with a standard error of 30%, where the settled value is 2.3e5.
- **Neutral nitrogen rings judged as azolates in acid.** Was: The rule that azolate frameworks break down in acid was applied to every zinc, copper, cobalt or nickel framework held by a five-membered nitrogen ring. Neutral imidazole, triazole and pyrazole linkers fell under it, and frameworks with real azolates escaped it if they also held pyridine. Now: The rings are read from the file. Azolates fail at pH 2.2, alone or beside neutral donors. Neutral rings count like pyridine, for which no test in acid was found. Nickel pyrazolates are unknown, because Ni3(BTP)2 survives two weeks in boiling water from pH 2 to 14 (10.1039/c1sc00136a, abstract). Effect: At pH 2.2 ten entries of CoRE MOF 2024 are no longer rejected and three are now. Among all supplied files 275 structures pass that had failed, 513 go to review, and 197 fail that had not. At pH 7 this rule changes nothing.
- **Linkers whose charge was miscounted.** Was: A porphyrin on a metal counted as -4 instead of -2, ring N-oxides and rings that share a nitrogen counted wrongly, and a metal could take any charge on record, such as zinc(I), which hid missing ions. Now: The screen counts these linkers as they are, and leaves the charge open where the atoms do not tell it. Unusually low charges are accepted only for rhenium, ruthenium, osmium, rhodium and iridium. A surplus that a hydroxide on aluminium, iron, zirconium or a similar metal can explain gets a warning. Effect: Of 185,286 distinct structures 980 that had not failed now do, because their formula does not add up, and 322 no longer fail. The original pipeline keeps its rule. Where that makes a difference, the entry is listed in results/screen/all/validation/core2024_differences.csv.
- **Structures rejected only for misplaced hydrogens or loose ions.** Was: One impossible distance anywhere in a file failed it, even between calculated hydrogens or inside a loose perchlorate. The limits for S-O and Cl-O bonds were also longer than some real bonds. Now: The same rules are applied again to the framework alone. If it is sound, the file goes to review. The two limits follow the usual lengths of these bonds in the supplied files, 1.45 and 1.42 Å. Effect: Of 11,908 structures rejected this way 2,253 go to review and 31 pass; 4,193 fail another check. Sending them to review is a judgement call.
- **Atoms counted in two different cells.** Was: The new charge balance counts in the smallest cell of a crystal, but the stability rules compared its numbers with the metals in the file's cell, which is often larger. Now: Both count per cell of the file, and a test covers it. Effect: Found before the full run had finished. 50 structures with MOF-5's zinc cluster would have passed at pH 7, and 56 with iron or chromium, such as MIL-53(Cr), would have failed at pH 2.2.
- **Bare metals in the new screen.** Was: Looked for at tabulated bond lengths, which misses most five-coordinate aluminium, chromium and iron and the second copper of a paddle wheel. Now: Looked for at the length of the metal's own bonds. Effect: The warnings change, the likely surface charge at pH 7, and now and then which file stands for a framework. No verdict depends on it.
- **Computer models with an exchanged metal.** Was: Judged by their own atoms alone. Now: A model goes to review if the crystal it was made from lacks its ions or part of its atoms. Effect: 14 of the 1,357 structures known only as such models move from PASS to REVIEW.
- **The second set of atomic charges.** Was: Taken from the package pyeqeq 0.0.10 and treated as a property of the crystal. Now: The package cuts its lattice sums off too early. Moving the origin of the cell changed its charges by 0.035 e at the median over 73 frameworks, and by up to 11 e for one atom. The screen solves the same published equations (10.1021/jz3008485) with converged sums. Effect: The original pipeline still runs the package. Its finding stands: over the 109 frameworks that settle with both sets of charges, Kendall's tau between the water affinities from PACMAN's and EQeq's charges is 0.26 with converged sums and 0.25 with the package's. The charges only test how firm the order is; no verdict depends on them.
- **Frameworks that stood in the new screen's ranking twice.** Was: Dimethylformamide, dimethyl sulfoxide and similar solvents on a metal were not recognised, because the charge rule cannot tell their oxygen from an alkoxide's. A crystal with such a solvent counted as another framework than the same crystal without it. Layered frameworks were also split by how many layers a cell holds. Now: These solvents are named by their formulas, and files of one crystal count as one framework. A bare version that another crystal shows by itself stays a framework of its own, such as the parent of a series with different amines on its metals. Effect: About 1,050 rows fewer in the ranking, found before the full run had finished. Once the solvents were known, the formulas of 24 passing structures turned out not to balance. They fail now, and 21 others go to review.
- **Carbon dioxide in the pores.** Was: Counted as a carboxylate and kept as an anion, because the valence rules look only at which atoms are bound. Now: If its three atoms lie on a line it is carbon dioxide, and it is removed like any other gas. Effect: 15 structures, found before the full run had finished. No verdict changes, but their pores are now measured empty.
- **The memory that a DFT check needs.** Was: Estimated from the volume of the cell: 14.0 GiB for TUDPUH, just under the limit of 14.4. Now: Estimated from the points of the density grid. TUDPUH's cell is slanted and needs 27 million of them, as many as a cube with 1.4 times its volume. The formula gives 18.5 GiB, and 18 to 19 were seen. Effect: The computer moved memory to disk, free disk fell to 7 GiB, and the queue stopped at rank 12. TUDPUH keeps its DFT value for HMF, which was finished, and gets none for levulinic acid and water. No verdict or rank depends on it.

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
- **Database.** The rankings of this report cover the openly released part of CoRE MOF 2024. ZIF-90 and ZIF-93 are not in it and were judged on their papers alone. The screen of all supplied files covers more, but most of those files do not say which paper they come from.
- **Stability.** 960 of 1,472 calls for the acidic feed rest on the class of metal and linker and 452 entries have no evidence. 51 entries were tested themselves.
- **Water near O-H and N-H groups.** The published force field keeps water too far from them. In the 75 frameworks with such groups where both values are settled, a softer hydrogen raises the computed attraction to water 1.5 times in the median one and up to 38 times (`2020[In][nan]3[ASR]1`). The ranking uses the published force field and counts the difference as an error.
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
