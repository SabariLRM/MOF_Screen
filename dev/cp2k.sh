#!/bin/zsh
# After the refresh: the 26 CP2K energies one at a time, then UMA against them.
cd /Users/user45/Documents/mof-hmf || exit 1
L=/private/tmp/scratchpad/logs
while pgrep -f "early.sh" > /dev/null; do sleep 2; done
.venv/bin/python bin/run.py ml cp2k > $L/cp2k.log 2>&1; r=$?; tail -30 $L/cp2k.log | cut -c1-260; [ $r = 0 ] || exit $r
.venv/bin/python bin/run.py ml dft > $L/ml_dft.log 2>&1; r=$?; tail -60 $L/ml_dft.log; exit $r
