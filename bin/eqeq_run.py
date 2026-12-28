"""EQeq charges (pyeqeq) for one CIF per argument, in file order; runs inside opt/venv-mofchecker."""
import json, sys
from importlib.metadata import version
from pyeqeq import run_on_cif
for p in sys.argv[1:]:
    out = dict(coreid=p.rsplit("/", 1)[1][:-4], tool="pyeqeq " + version("pyeqeq"))
    try: out["q"] = [float(x) for x in run_on_cif(p)]
    except Exception as e: out["error"] = repr(e)[:200]
    print(json.dumps(out), flush=True)
