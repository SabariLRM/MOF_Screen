"""Dry run of the report into the computer's folder for temporary files. Real records, read even if stale. Stand-ins: the softer-hydrogen pass (every framework with O-H or N-H shifted by +0.3) and, with 'dft', DFT values.
Nothing here is a result."""
import json, re, sys, tempfile, traceback
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from hmfscreen import prov
S = Path(tempfile.gettempdir()); mode = sys.argv[1] if len(sys.argv) > 1 else "none"
def load(p):
    d = json.loads((prov.ROOT / p).read_text())["output"]
    if str(p) == "results/henry.json" and "soft_hydrogen" not in d:
        F = {i: dict(r, henry_mol_kg_Pa=2 * r["henry_mol_kg_Pa"], henry_err=2 * r["henry_err"]) for k, (i, r) in enumerate(d["frameworks"].items()) if "error" not in r and k % 2}
        from hmfscreen import henry; d["soft_hydrogen"] = dict(frameworks=F, summary=dict(henry.summary(F), **henry.shift(d["frameworks"], F)))
    if str(p) == "results/charges.json":
        for r in d["frameworks"].values(): r.setdefault("eqeq_err", 0.1 * r["eqeq"] if r["eqeq"] else None)
    if str(p) == "results/ml_dft.json" and mode != "none":
        off = dict(good=3.0, bad=12.0)[mode]
        for k, r in enumerate(d["rows"]): r["dft_kJ_mol"] = r["uma_kJ_mol"] + off * (-1) ** k
        import numpy as np; d["rms_difference_kJ_mol"] = {k: float(np.sqrt(np.mean([(r[k] - r["dft_kJ_mol"]) ** 2 for r in d["rows"]]))) for k in ("uma_kJ_mol", "uma_separate_runs_kJ_mol", "classical_kJ_mol")}; d["agrees"] = dict(links_cut=mode == "good", usual_recipe=False)
    if str(p) == "results/channels.json" and "no_room" not in d["summary"]:
        from hmfscreen import channels
        real = {"2015[Zr][fcu]3[ASR]1": dict(stackable_faces=4, faces_mmol_g=2.4, donors=2, acceptors=16, any_specific_contact=True, placements_that_fit=53, tries=87000), "2015[Zn][sod]3[ASR]1": dict(stackable_faces=0, faces_mmol_g=0.0, donors=0, acceptors=0, any_specific_contact=False)}
        for k, (i, r) in enumerate(d["frameworks"].items()):
            r["overlap_allowed"] = real.get(i) or dict(stackable_faces=2 * r["pi_stacking"]["stackable_faces"], faces_mmol_g=(1 + k % 2) * r["pi_stacking"]["faces_mmol_g"], donors=channels.donors(r), acceptors=(1 + k % 3) * r["hbond_framework_acceptor"]["reached"], any_specific_contact=r["any_specific_contact"] or bool(k % 2), **(dict(placements_that_fit=k % 4, tries=1522000) if r["confinement"]["placements_that_fit"] < 40 else {}))
        d["summary"] = channels.summary(d["frameworks"])
    if str(p) == "results/benchmark.json" and "relaxed_geometries" not in d:
        from hmfscreen import benchmark; d["relaxed_geometries"] = benchmark.relaxed()
    return d
prov.load = load
from hmfscreen import rank, report as r, report_text as t
r.OUT = S / f"dry_{mode}"; r.OUT.mkdir(exist_ok=True)
D = {n: load(f"results/{n}.json") for n in r.RECORDS}; R = {s: rank.ranked(s) for s in (r.A, r.B)}; F = r.tables(D, R); print({k: v["rows"] for k, v in F.items()}); C = t.verification(D); text = t.write(D, R, C); (r.OUT / "REPORT.md").write_text(text); print("words", len(text.split()))
