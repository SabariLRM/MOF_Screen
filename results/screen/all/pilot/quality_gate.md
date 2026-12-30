# Quality gate of the pilot

**Passed**, 2026-12-30 14:12. The pilot takes 20 structures, one from every collection first, then one from every part of every collection, drawn at random within a
part with a fixed seed. Whether a structure is likely to pass plays no part. Beside it run the 1,472 entries of the original CoRE MOF 2024 screen and
the sample of the second open database, both as validation. The gate asks whether the software and the data can be trusted,
not whether the result is welcome.

- pass: software tests. 141 passed in 201.44s (0:03:21)
- pass: HMF, the acids and water are the molecules named. HMF verified, levulinic_acid verified, formic_acid verified, water verified
- pass: files, structures and checks add up. 20 files, 20 structures
- pass: a repeated calculation gives the same result. 41 results of 15 stages (opening, net, fit, hold, contacts, room, acid, geometry, rings, grip, balance, bare, without metal, on metals, eqeq) calculated again, all identical
- pass: no impossible values. geometry, density, packing and water affinity checked
- pass: tools worked. 0 of 20 structures lost to a tool or time limit, 2 allowed (a judgement call)
- pass: source files unchanged. 20 files hashed again
- pass: protected UMA and CP2K files unchanged. all recorded SHA-256 match
- pass: baseline results unchanged. all recorded SHA-256 match
- pass: the store is intact. ok
- pass: every difference from the CoRE MOF 2024 baseline is explained. 135 entries differ at pH 2.2, unexplained: none
- pass: CoRE MOF 2024's pore sizes are reproduced. median difference 0.0000 A over 100 entries

The selection is in `selection.csv`.
