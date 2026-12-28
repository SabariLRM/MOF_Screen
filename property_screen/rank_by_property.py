"""Property-only ranking for the acidic feed (pH 2.2). Reads snapshot_shortlist_A.csv and fit.json, writes ranking.csv.

Cheapest first: table look-ups (structure, pore opening, stability) have already removed most entries; then contacts and
fit; water affinity, the costliest, last. The three ranking properties are turned into percentiles among the frameworks compared and averaged with
equal weights. Nothing measured sets those weights, so 5,000 random sets show how far each place depends on them.
HMF's fit against levulinic acid's is listed but not ranked on. This predicts neither uptake nor selectivity.
"""
import csv, json, math
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
H = Path(__file__).resolve().parent; RES = H.parent / "results"
F = json.loads((H / "fit.json").read_text()); rec = {k: json.loads((RES / f"{k}.json").read_text())["output"]["frameworks"] for k in ("channels", "packing", "henry")}
num = lambda x: None if x in ("", "None", None) else float(x)
R = []
for r in csv.DictReader(open(H / "snapshot_shortlist_A.csv")):
    if r["list"] in ("supported", "contested") and num(r["tier"]) is not None:
        R.append(dict(id=r["database_id"], name=r["framework"] if r["framework"] != "None" else "", metals=r["metals"], topology=r["topology"], stability=r["stability"], evidence=r["stability_evidence"], faces=num(r["stackable_faces_mmol_g"]), room=num(r["packed_HMF_mg_g"]), dry=num(r["hydrophobicity"]), flags=r["flags"], amines=r["amines"], doi=r["doi"], role="untested"))
for i, n, m, t in (("2019[Zr][csq]3[ASR]1", "NU-1000", "Zr", "csq"), ("2015[Zr][fcu]3[ASR]1", "UiO-66", "Zr", "fcu")):
    R.append(dict(id=i, name=n, metals=m, topology=t, stability="supported", evidence="this_framework", faces=rec["channels"][i]["pi_stacking"]["faces_mmol_g"], room=rec["packing"][i]["packed_mg_g"], dry=-math.log10(rec["henry"][i]["henry_mol_kg_Pa"]), flags="bare metal in the database file" if n == "NU-1000" else "", amines="", doi="", role="measured, for comparison"))
for r in R:
    (a, n), (b, m) = F[r["id"]]["HMF"], F[r["id"]]["levulinic_acid"]; r["fit_ratio"] = (a / n) / (b / m) if a and b else None; r["fit_error"] = r["fit_ratio"] * math.sqrt(1 / a + 1 / b) if a and b else None
    w = []          # fcu, ftw and hcp nets have 12 or more links per node, so few open sites
    if "bare metal" in r["flags"]: w.append("bare metal may bind levulinic or formic acid")
    if set(r["metals"].split(",")) & {"Zr", "Hf"} and r["id"].split("][")[1].split("]")[0] not in ("fcu", "ftw", "hcp"): w.append("zirconium or hafnium node may have open sites that bind acids; check")
    if r["amines"]: w.append("amine groups may attract acids")
    r["acid_warning"] = "; ".join(w)
low = min(r["dry"] for r in R if r["dry"] is not None); X = np.array([[r["faces"], r["room"], r["dry"] if r["dry"] is not None else low] for r in R]); P = np.column_stack([(rankdata(c) - 1) / (len(R) - 1) for c in X.T])
s = P.mean(1); place = rankdata(-s, "min").astype(int); W = np.random.default_rng(0).dirichlet([1, 1, 1], 5000); Q = np.array([rankdata(-P @ w, "min") for w in W])
for k, r in enumerate(R): r.update(score=round(float(s[k]), 3), place=int(place[k]), top10_share=float((Q[:, k] <= 10).mean()))
R.sort(key=lambda r: r["place"]); C = ["place", "name", "id", "metals", "topology", "role", "stability", "evidence", "faces", "room", "dry", "score", "top10_share", "fit_ratio", "fit_error", "acid_warning", "flags", "doi"]
with open(H / "ranking.csv", "w", newline="") as f: w = csv.DictWriter(f, C, extrasaction="ignore"); w.writeheader(); w.writerows(R)
if __name__ == "__main__":
    print(len(R)); fr = [r["fit_ratio"] for r in R if r["fit_ratio"]]; print("fit ratio quantiles", np.quantile(fr, [0, .1, .5, .9, 1]).round(2), "missing", len(R) - len(fr))
    print("beyond 3 errors", [(r["place"], r["id"], round(r["fit_ratio"], 2), round(r["fit_error"], 2)) for r in R if r["fit_ratio"] and abs(r["fit_ratio"] - 1) > 3 * r["fit_error"]])
    for r in R:
        if r["place"] <= 18 or r["role"] != "untested": print(r["place"], r["name"] or "-", r["id"], r["stability"], r["evidence"], round(r["faces"], 1), round(r["room"]), r["dry"] and round(r["dry"], 1), r["score"], f"{r['top10_share']:.0%}", r["fit_ratio"] and round(r["fit_ratio"], 2), "|", r["acid_warning"], "|", r["flags"])
