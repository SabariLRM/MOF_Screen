# Where the work stands

28 December 2026, 22:50. The report in `report/` was last built at 21:28, before the changes listed under "Not in the report yet".

## Finished

- Screen of the open CoRE MOF 2024 release at both pH values, with its records in `results/`.
- Data from the twelve supplied papers, checked number by number against their text.
- UMA on the two measured isotherms: it fails the test that was written down before it ran.
- The classical model on the same two isotherms, by their slope at low concentration: it fails too.

## Running

- **CP2K against UMA.** 18 of 26 energies are done. The job resumes where it stopped: `bin/run.py ml cp2k`, then `bin/run.py ml dft`.
  Until both have ended, these must not change: `src/hmfscreen/ml.py`, `bin/uma_run.py`, `sampling.*`, `widom.*`, `config/uma.yaml`,
  `results/guests.json`, `results/node.json`, `src/hmfscreen/dft.py`.

## Not in the report yet

- **Isotherm points of the three ZIFs.** Fig. 3a of 10.1016/j.ces.2014.07.017 had been overlooked. It is now read and checked against the
  printed maxima and fits. At the feed's concentration ZIF-93 becomes 73 to 98 mg/g (it was 73). ZIF-8 and ZIF-90 do not change.
- **The slope test compares unlike things in ZIF-8.** It puts one HMF molecule into an empty pore. The lowest measured point already holds
  about one HMF per cage. The report's "2,000 times too weak" (classical) and "4,200 times too weak" (UMA) are therefore true of an empty
  pore only, and the sentences that rest on them have to be rewritten.
- **A test with filled pores** (`gcmc.c`, `gcmc.py`, stage `s6e_filled_pores`). What would falsify it was written down before the first run.
  First trials, not results: rigid ZIF-8 holds at most four HMF per cage in the model, 369 mg/g against 466 measured. Runs that start
  from an empty and from a filled pore disagree by more than a factor of ten in concentration, so they have not converged. A sampler
  that visits every loading equally often is written and tested on simple cases, and has not been run yet.
- **Softer hydrogen and small overlaps between atoms** as second passes in `channels` and `henry`: code and tests are done, the stages
  have not been run again.

## Next

The final run of every stage waits for the screen of all supplied datasets, which is built on the branch `screen-all-datasets`.
