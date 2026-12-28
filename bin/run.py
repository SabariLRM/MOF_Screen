#!/usr/bin/env python3
"""Entry point: bin/run.py <stage> [options]. Each stage runs alone."""
import importlib, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
STAGES = dict(target="target", identity="identity", packing="packing", zifs="zifs", digitise="digitise", sources="sources", literature="literature", mofcheck="mofcheck", abstracts="abstracts", ingest="sanity", geometry="geometry", stability="stability",
              channels="channels", charges="charges", henry="henry", reparse="reparse", guests="guests", hydration="hydration", torsions="torsions", validate="validate", node="node",
              compete="compete", filled="gcmc", screen="screen.main", ml="ml", dft="dft", benchmark="benchmark", report="report", all="all")
if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in STAGES:
        sys.exit(f"usage: bin/run.py {{{','.join(STAGES)}}}")
    mod = importlib.import_module("hmfscreen." + STAGES[sys.argv[1]])
    getattr(mod, "main", lambda a: mod.run())(sys.argv[2:])
