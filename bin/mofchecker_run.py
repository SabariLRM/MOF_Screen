"""Run MOFChecker on one CIF per argument; runs inside opt/venv-mofchecker."""
import json, sys, warnings
warnings.filterwarnings("ignore")
import pymatgen.analysis.local_env as le
# pymatgen renamed these classes after mofchecker 0.9.6; the alias restores the names only.
for new in [n for n in dir(le) if n.startswith("BrunnerNN")]:
    old = new.replace("BrunnerNNReal", "BrunnerNN_real").replace("BrunnerNNReciprocal", "BrunnerNN_reciprocal").replace("BrunnerNNRelative", "BrunnerNN_relative")
    if not hasattr(le, old): setattr(le, old, getattr(le, new))
from mofchecker import MOFChecker
KEEP = ("has_atomic_overlaps has_overcoordinated_c has_overcoordinated_n has_overcoordinated_h has_undercoordinated_c "
        "has_undercoordinated_n has_undercoordinated_rare_earth has_suspicicious_terminal_oxo has_oms").split()
if sys.argv[1:2] == ["--slow"]: KEEP = ["has_lone_molecule", "has_high_charges"]; del sys.argv[1]      # annotations, minutes on a large cell
for p in sys.argv[1:]:
    cid = p.rsplit("/", 1)[1][:-4]; out = dict(coreid=cid)
    try:
        m = MOFChecker.from_cif(p)          # each check on its own: get_mof_descriptors() also hashes the graph, which takes minutes
        for k in KEEP: v = getattr(m, k); out[k] = v if v is None else bool(v)
    except Exception as e: out["error"] = repr(e)[:200]
    print(json.dumps(out), flush=True)
