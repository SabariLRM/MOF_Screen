"""Work the screen command may use and must never change: UMA's code, weights and geometries, the CP2K comparison, and the
baseline records of the CoRE MOF 2024 screen. Their SHA-256 were recorded before the command was written.

python -m hmfscreen.screen.protect record    write the list once; refuses to replace it
python -m hmfscreen.screen.protect           compare the files with the list
"""
from __future__ import annotations
import json, subprocess, sys
from .. import prov

OUT = prov.ROOT / "config/protected.json"
WORK = ["src/hmfscreen/ml.py", "bin/uma_run.py", "config/uma.yaml", "opt/uma/*.pt", "results/ml_*.json", "results/raw/ml/**/*", "dft/**/*"]
BASELINE = ["results/*.json", "results/raw/**/*", "property_screen/*"]


def found(patterns) -> list:
    return sorted({p for g in patterns for p in prov.ROOT.glob(g) if p.is_file() and not p.name.startswith(".") and "__pycache__" not in p.parts})


def record() -> dict:
    """The named files, and every file the UMA and CP2K records say they were computed from."""
    if OUT.exists(): raise SystemExit(f"{OUT.name} exists; the recorded checksums are never replaced")
    work = {str(p.relative_to(prov.ROOT)) for p in found(WORK)}
    for r in ("ml_geometries", "ml_isotherms", "ml_dft"): work |= set(json.loads((prov.ROOT / f"results/{r}.json").read_text())["inputs"])
    base = {str(p.relative_to(prov.ROOT)) for p in found(BASELINE)} - work; h = lambda k: prov.digest(k) if "#" in k else prov.sha256(prov.ROOT / k)
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=prov.ROOT, capture_output=True, text=True).stdout.strip()
    out = dict(what="SHA-256 of files that must stay as they are. `file#entry` is one entry of a settings file.", commit=commit, uma_and_cp2k={k: h(k) for k in sorted(work)}, baseline={k: h(k) for k in sorted(base)})
    prov.write_json(OUT, out); return out


def changed(part="uma_and_cp2k") -> list:
    """Protected files whose content is no longer what was recorded, or that are gone."""
    out = []
    for k, v in json.loads(OUT.read_text())[part].items():
        p = prov.ROOT / k.partition("#")[0]
        if not p.exists() or (prov.digest(k) if "#" in k else prov.sha256(p)) != v: out.append(k)
    return out


if __name__ == "__main__":
    if sys.argv[1:] == ["record"]: d = record(); print({k: len(v) for k, v in d.items() if isinstance(v, dict)})
    for part in ("uma_and_cp2k", "baseline"): print(part, "changed:", changed(part) or "none")
