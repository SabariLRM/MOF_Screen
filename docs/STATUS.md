# Where the work stands

29 December 2026, 06:10. The report in `report/` was last built on 28 December at 21:28. It is out of date until the original pipeline has
been run once more (see "Next").

## Finished

- **Original screen** of the open CoRE MOF 2024 release at both pH values, with its records in `results/`.
- **Data from the twelve supplied papers**, checked number by number against their text.
- **UMA on the two measured isotherms:** it fails the test that was written down before it ran.
- **The classical model on the same two isotherms,** by their slope at low concentration: it fails too.
- **CP2K against UMA.** All 26 energies have converged. At six geometries UMA differs from DFT by 5.2 kJ/mol (root mean square; limit 5.7).
  Its usual recipe, the difference of separate runs, misses by 10.9. The pass depends on the planned correction for basis-set overlap: without it the
  difference would be 11.9.
- **The `screen` command** for any folder of CIF files (`docs/SCREEN.md`), its tests, and its pilot of 20 structures with the quality gate.

## Running

- **The screen of all 260,971 supplied files** (`bin/run.py screen .`, results in `results/screen/all/`). Inventory, cleaning and the pilot
  are done. Pore sizes, then the fit of HMF, then the properties of about 13,000 frameworks follow, then the ranking and up to six hours of
  binding estimates in the order of the ranking. It can be stopped at any time; the same command goes on where it was. While it runs, do
  not edit `src/hmfscreen/screen/`, the modules it imports, `config/screen.yaml`, `config/stability.yaml` or `config/benchmark.yaml`.

## Next

1. **The test with filled pores**, `bin/run.py filled`, about 1 h 45 min. Its criterion stands in `config/stages.yaml` and was written before the first
   run. That run, on 29 December at 03:00, gave no answer because single walks got stuck; hotter copies of the pore now swap states with the cold one.
   The report has words for every way it can end.
2. **A closer look at the papers behind the frameworks that rank highest**, for stability in water and acid.
3. **The final run of the original stages**, `dev/final.sh`, about 90 min. It must come after the screen's last check of the baseline files,
   because it rewrites their records. Then the whole test suite. Two tests fail until then: `test_report.py::test_every_database_entry_is_on_the_shortlist_or_excluded_with_a_reason`
   and `test_stability.py::test_every_call_that_decides_carries_a_doi`; both read records that are older than the evidence tables.

Corrections made along the way are listed in `config/findings.yaml` and printed in the report.
