# Heavy calculations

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
