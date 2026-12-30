# The last complete run of the original screen

Made on 30 December 2026 by [`dev/final.sh`](../dev/final.sh), after the last corrections. It ran every stage again in a copy of the project, then the tests.

**Start with [REPORT.md](REPORT.md).** The tables behind it lie beside it. `results/` holds one record per stage and, in `results/raw/`, what the tools printed. A path such as `results/raw/…` inside a record means the
file in this folder.

It does not replace the run of 28 December in `../results/` and `../report/`. That run is the baseline which the `screen` command is compared with, and its brief forbids overwriting it.

## What differs from 28 December

**The answer is the same.** The measured frameworks stand in the same order in both feeds, and the first tiers of untested frameworks hold the same 11 (acidic) and 14 (neutral) members.

| | 28 December | now |
| --- | --- | --- |
| Entries excluded at pH 2.2 | 1,181 | 1,176: ten are no longer rejected, because their nitrogen rings are neutral and not azolates; five are new, three with azolates and two reported to suffer in water |
| Entries excluded at pH 7 | 686 | 704: fourteen with MOF-5's zinc cluster, MIL-53(Fe), two of an indium framework and one of cadmium, all on published breakdowns |
| Uptake of ZIF-93 at the feed, mg/g | 73 | 73 to 98, read from the paper's figure as well |
| Tests of the classical model | first slope of both isotherms | the same, and both isotherms with the pores filled: passes on ZIF-8, fails on NU-1000 |
| Corrections listed | 27 | 67 |

Stages whose inputs had not changed gave the same numbers again: identities, formulas, pore sizes, checks of bonds, packing and torsions without a single difference. UMA's isotherm test, repeated on the graphics
processor, came back within 0.002 %: 13,327 L/kg for NU-1000 and 0.0371 for ZIF-8, as before. (With the hydrogens at the lengths that neutron diffraction finds it changes; see [NOTES.md](../docs/NOTES.md).) All 905 stored outputs of the tools were read again and gave the recorded values.
