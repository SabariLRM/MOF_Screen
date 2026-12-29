#!/bin/zsh
# The last full re-run of the original pipeline: every stage again on the same inputs, then the copied values and the kept raw outputs.
# The second line runs a stage only if its inputs have changed. That covers the records which the comparison of UMA with CP2K rests on, so that their
# files stay as they are, and the test with filled pores, which takes 1 h 45 min and was finished on 29 December with the present code. CP2K itself
# is never run from here.
cd /Users/user45/Documents/mof-hmf || exit 1
L=/private/tmp/scratchpad/logs
.venv/bin/python bin/run.py all --force target identity ingest geometry "geometry reexecute" mofcheck stability channels "channels sensitivity" packing henry charges zifs torsions > $L/final_1.log 2>&1; r=$?; tail -40 $L/final_1.log; [ $r = 0 ] || exit $r
.venv/bin/python bin/run.py all > $L/final_2.log 2>&1; r=$?; tail -40 $L/final_2.log; [ $r = 0 ] || exit $r
.venv/bin/python bin/run.py sources /Users/user45/Downloads 2>&1 | tail -3
.venv/bin/python bin/run.py reparse 2>&1 | tail -10
