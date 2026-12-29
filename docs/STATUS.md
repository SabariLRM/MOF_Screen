# Where the work stands

29 December 2026, 14:10. The report in `report/` was last built on 28 December at 21:28. It is out of date until the original pipeline has
been run once more (see "Next").

## Finished

- **Original screen** of the open CoRE MOF 2024 release at both pH values, with its records in `results/`.
- **Data from the twelve supplied papers**, checked number by number against their text.
- **UMA on the two measured isotherms:** it fails the test that was written down before it ran.
- **The classical model on the same two isotherms.** By their slope at low concentration it fails on both. With HMF already in the pores
  (`bin/run.py filled`, `results/filled_pores.json`) it passes on ZIF-8 and fails on NU-1000, where it binds HMF 13 times too strongly and a factor
  of 8 was allowed. Both had to pass, so simulated uptake and selectivity stay `None`.
- **CP2K against UMA.** All 26 energies have converged. At six geometries UMA differs from DFT by 5.2 kJ/mol (root mean square; limit 5.7).
  Its usual recipe, the difference of separate runs, misses by 10.9. The pass depends on the planned correction for basis-set overlap: without it the
  difference would be 11.9.
- **The `screen` command** for any folder of CIF files (`docs/SCREEN.md`), its 94 tests, and its pilot of 20 structures with the quality gate.
- **Corrected rules of the screen**, found by looking at the frameworks that ranked high: ions that had been taken out as solvent, files whose ions are
  missing, water's affinity where random placements do not settle, and nitrogen rings that are not azolates.

## Running

- **The screen of all 260,971 supplied files** (`bin/run.py screen .`, results in `results/screen/all/`), restarted at 14:05 under the corrected rules.
  It takes about 14 hours: the pilot, about 13,600 passing frameworks with their properties, the tables, then up to six hours of binding estimates in
  the order of the ranking. It can be stopped at any time; the same command goes on where it was. While it runs, do not edit `src/hmfscreen/screen/`,
  the modules it imports, `config/screen.yaml`, `config/stability.yaml`, `config/benchmark.yaml` or `data/cod/compared.json`.

## Next

1. **A last look at the frameworks that really rank highest**: their papers, their ions and whether the file holds the whole crystal.
2. **The final run of the original stages**, `dev/final.sh`, about 90 min. It must come after the screen's last check of the baseline files,
   because it rewrites their records. Then the whole test suite. Two tests fail until then: `test_report.py::test_every_database_entry_is_on_the_shortlist_or_excluded_with_a_reason`
   and `test_stability.py::test_every_call_that_decides_carries_a_doi`; both read records that are older than the evidence tables.

Corrections made along the way are listed in `config/findings.yaml` and printed in the report.
