"""Is every database entry either on the shortlist (itself or as a listed copy) or on the exclusion list with a reason, and never on both?"""
import csv, sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from hmfscreen import db, prov
ids = set(db.table().index); d = prov.ROOT / (sys.argv[1] if len(sys.argv) > 1 else "report")
for s in "AB":
    S = list(csv.DictReader(open(d / f"shortlist_{s}.csv"))); E = list(csv.DictReader(open(d / f"exclusions_{s}.csv")))
    on = set()
    for r in S:
        if r["database_id"] != "None": on.add(r["database_id"])
        on |= {c for c in (r.get("copies") or "").split("; ") if c and c != "None"}
    off = {r["database_id"] for r in E}; print(s, "entries", len(ids), "| on shortlist", len(on & ids), "| excluded", len(off), "| on both", len(on & off), sorted(on & off)[:6], "| on neither", len(ids - on - off), sorted(ids - on - off)[:6], "| excluded without a reason", sum(not r["reason"] or r["reason"] == "None" for r in E), "| shortlist rows without a basis", sum(not r["basis"] or r["basis"] == "None" for r in S))
