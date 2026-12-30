#!/bin/zsh
# The last full re-run of the original pipeline, beside the stored results and not over them.
#
#   dev/final.sh FOLDER              every stage in FOLDER, a new folder on the same disk; then the tests; then the results go to rerun/
#   dev/final.sh FOLDER              again, after it was stopped: goes on behind the stages that have finished
#   dev/final.sh FOLDER STAGE ...    a trial: only these stages, and nothing is stored
#
# PAPERS names the folder with the supplied papers, ~/Downloads if it is not set.
#
# results/, report/ and property_screen/ hold the results of 28 December. They are the baseline of the `screen` command, and its brief forbids overwriting them. So the stages run
# in a copy of the project. The copy shares its blocks with the originals and takes hardly any room. Its lock is the project's own, so nothing expensive can run in both at once.
#
# The second call of `all` runs a stage only if its inputs have changed. That covers the records which the comparison of UMA with CP2K rests on, so that they stay as they are, and the
# test with filled pores, which takes 1 h 45 min and was finished on 29 December with the present code. CP2K itself is never run from here.
#
# UMA's isotherm stage keeps freed graphics memory if nobody stops it: on 30 December it held 30 GB on a computer with 24. The two PYTORCH variables cap it as the screen does (graphics_memory in
# config/screen.yaml); they change no number.
P=${0:A:h:h}
export PYTORCH_MPS_HIGH_WATERMARK_RATIO=0.6 PYTORCH_MPS_LOW_WATERMARK_RATIO=0.3
[[ -n $1 && ( ! -e $1 || ( $# -eq 1 && -e $1/logs/final_1.done ) ) ]] || { echo "usage: dev/final.sh FOLDER [STAGE ...], where FOLDER does not exist yet or holds a run that was stopped after its first part"; exit 1 }
W=${1:A}; shift
[[ $# -gt 0 || ! -e $P/rerun ]] || { echo "rerun/ holds an earlier re-run; move it away first"; exit 1 }

if [[ ! -e $W ]]; then
mkdir -p $W/opt $W/results/screen/all && cd $P || exit 1
for x in README.md bin competition config data dev dft docs env logs report src tests; do cp -cRp $x $W/$x || exit 1; done
for x in pyscf-smd raspa2 xtb-6.8.0 zeo++-0.3; do cp -cRp opt/$x $W/opt/$x || exit 1; done
for x in opt/uma opt/venv-mofchecker opt/venv-pacman opt/venv-uma .venv dataset results/.expensive.lock; do ln -s $P/$x $W/$x || exit 1; done
cp -cp results/*.json $W/results/ && cp -cRp results/raw $W/results/raw && cp -cp results/screen/all/summary.json results/screen/all/ranking.csv $W/results/screen/all/ || exit 1
find $W/src $W/bin $W/tests -name __pycache__ -prune -exec rm -r {} +
fi

cd $W || exit 1; run=(.venv/bin/python bin/run.py)
say() { print -r -- "$(date +%H:%M) $1" }
step() { local log=logs/$1.log; shift; "$@" > $log 2>&1; local r=$?; tail -40 $log; [[ $r = 0 ]] || { say "stopped: see $W/$log"; exit $r } }
if [[ $# -gt 0 ]]; then say "trial in $W: $*"; step trial $run all --force "$@"; exit; fi

if [[ ! -e logs/final_1.done ]]; then
  say "every stage from its inputs"; step final_1 $run all --force target identity ingest geometry "geometry reexecute" mofcheck stability channels "channels sensitivity" packing henry charges zifs torsions
  touch logs/final_1.done
fi
say "copied values against the papers"; step sources $run sources ${PAPERS:-$HOME/Downloads}          # the report refuses to be written without it
say "the stages that rest on them"; step final_2 $run all
say "kept raw outputs, read again"; step reparse $run reparse
say "the report once more"; step report $run report
# left out: the test that the protected records are unchanged. It speaks about the project; the copy has just made some of them anew
say "tests"; step tests .venv/bin/python -m pytest -q -p no:cacheprovider --deselect tests/test_screen.py::test_28_protected_work_is_unchanged tests

# the report itself lies in rerun/, not deeper, so that its link to the report of the large screen holds
mkdir -p $P/rerun/results && cp -Rp report/. $P/rerun/ && cp -p results/*.json $P/rerun/results/ && cp -Rp results/raw $P/rerun/results/raw && say "stored in $P/rerun"
