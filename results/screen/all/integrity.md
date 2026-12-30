# Integrity after the full run

2026-12-30 14:15

- pass: files, structures, checks and ranks add up
- pass: UMA's code, weights and geometries and the CP2K inputs and outputs have the recorded SHA-256
- pass: the baseline results have the recorded SHA-256
- pass: all 260,971 source CIFs hashed again, none changed
- pass: 300 random structures settled by a quick Zeo++ value were run again at full accuracy, and every verdict stood
- pass: every entry of the original screen has its old verdict or a reason why not (`validation/core2024_full_run_differences.csv`)
- note: files that count as duplicates take the pore verdict of one of them. Of 300 random ones whose opening lies close to a limit, 11 would have got another verdict on their own (3 fail instead of review, 3 review instead of pass, 3 pass instead of review, 2 review instead of fail).
- note: Zeo++ takes hydrogens where the file has them. X-rays place them about 0.14 A too close to their atoms, so openings read slightly wide. 2,291 ranked frameworks pass by less than 0.3 A. Of 300 random ones, 83 would be narrower than HMF with the bond lengths from neutron diffraction (10.1107/S0108768110012048), and would be in review. That makes about 630 of all ranked frameworks.
