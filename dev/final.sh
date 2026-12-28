#!/bin/zsh
# The last full re-run: every stage again on the same inputs, then the copied values and the kept raw outputs.
cd /Users/user45/Documents/mof-hmf || exit 1
L=/private/tmp/scratchpad/logs
.venv/bin/python bin/run.py all --force > $L/final_all.log 2>&1; r=$?; tail -60 $L/final_all.log; [ $r = 0 ] || exit $r
.venv/bin/python bin/run.py sources /Users/user45/Downloads 2>&1 | tail -3
.venv/bin/python bin/run.py reparse 2>&1 | tail -10
