"""Validation of the new checks: CoRE MOF 2024 against the original pipeline's verdicts and pore sizes, and a sample of a second database.

config/baseline_core2024.json holds what the original pipeline decided for each of its 1,472 entries before this command
existed. Every entry is screened again from its CIF. Each difference is listed with the rule that changed and the numbers behind it;
one that no changed rule explains is marked unexplained. Nothing is adjusted to make the two agree.
"""
from __future__ import annotations
import json, math, random
from collections import Counter
from .. import db, prov
from . import evidence, judge, pores
from .settings import cfg, limit

RECORD = prov.ROOT / "config/baseline_core2024.json"
SECOND = "hmof_sample"; SAMPLE = 100          # entries whose pore size is computed again, drawn at random
OLD = dict(s1_sanity="structure and formula", s2_geometry="pore opening", s1b_mofchecker="MOFChecker", s3_stability="stability")


def entries() -> dict: return json.loads(RECORD.read_text())["entries"]


def paths() -> dict: return {i: db.cif(i) for i in entries()}


def why(old, new, c, z, fit, pld) -> tuple:
    """(kind, explanation) for one entry in one feed. old: the baseline's gate and reason; new: this command's case."""
    w = pores.width(); m = limit("pore_review_margin")["value_A"]; o, r = old["failed"], old["reason"] or ""; st, k = new["status"], new["check"]; p = z.get("limiting_A") if z else None
    if o is None and st == judge.PASS: return "same", None
    if o is not None and st == judge.FAIL: return "same", None if (o == "s3_stability") == (k == "G") else f"both reject it, the baseline for {OLD.get(o, o)}, this run at {judge.CHECKS[k]}"
    drawn = k == "B" and st == judge.REVIEW and not new.get("apart") and "hydrogens or ions misdrawn"
    if drawn and o in ("s1_sanity", "s1b_mofchecker"): return drawn, f"the baseline rejected it for its structure too ({r}). Now: {new['reason']}"
    if doubt := {"B": drawn or new.get("apart") and "parts apart", "C": new.get("missing")}.get(k):
        s, a, b = judge.status(x := [t for t in new["steps"] if tuple(t[:2]) != (k, judge.REVIEW)]); kind, text = why(old, dict(new, status=s, check=a, reason=b, steps=x) | {{"B": "apart", "C": "missing"}[k]: None}, c, z, fit, pld)
        return (doubt, new["reason"]) if kind == "same" else (kind, f"{text}. Now in review because {new['reason']}")
    q = c.get("charge", {}); fl = c.get("flags", [])
    turned = "" if p is None or pld is None or abs(p - pld) > limit("zeo_shortcuts")["scatter_A"] else ". The two differ by less than Zeo++'s value changes when the same crystal is written in another cell"
    if k in ("D", "E") and o is None and p is not None and pld >= w > p: return "pore size", f"the table's opening is {pld:.3f} A, Zeo++ gives {p:.3f} A on the cleaned structure, on the other side of HMF's {w:.3f} A{turned}"
    if new.get("opens") and st == judge.REVIEW and o == "s2_geometry": return "flexibility", f"published as a framework that opens, {judge.ONLY_SMALLER}. The new brief does not let the rigid crystal alone reject such a framework, so it goes to review"
    if k in ("D", "E") and st == judge.REVIEW and o in ("s2_geometry", "s3_stability", None): return "review margin", f"opening {p:.3f} A, less than {m:g} A below HMF's {w:.3f} A. The baseline rejected anything narrower than HMF; the new brief sends this range to review" + ("" if o != "s3_stability" else ". The baseline had rejected it for its stability")
    if o is None and k == "F": return "placement search", f"the opening is wide enough ({p:.3f} A), but no shape of HMF fits anywhere in {fit['attempts']:,} placements. The baseline did not test the shape at this point and kept such entries; its own contact stage gave them no room"
    if o == "s1_sanity" and "balance" in r and st in (judge.PASS, judge.REVIEW) and k != "C": return "charge rule", {"balanced": "the formula balances now: " + ("a porphyrin or a similar linker counts as -2; the baseline's rule gives it -4, which is wrong" if q.get("linkers_with_joined_pyrroles") else "small anions such as thiocyanate and dicyanamide count as charged; the baseline's rule counted them as neutral, which is wrong"),
        "undetermined": "its charge cannot be settled" + (" because the metal needs an oxidation state outside the usual ones" if q.get("unusual_state") else f" because the atoms of {', '.join(q['charge_not_told'])} do not tell its charge" if q.get("charge_not_told") else " because of groups whose charge depends on bonding, such as sulfur on one carbon") + "; the brief says an undetermined charge is not a failure",
        "protons_missing": "the formula balances if hydrogens that the file seems to lack are added", "node_protons_missing": ("the nitrogen rings of its linkers count as less negative now, where the baseline's rule gave them too much charge, and " if q.get("linkers_with_joined_pyrroles") else "") + "the formula balances if the node's hydrogens are added", "node_hydroxide_unclear": "the formula balances if part of the water or hydroxide on the metal node has fewer hydrogens than in the file, or if hydroxide went with the solvent; X-rays do not settle that"}.get(q.get("verdict"), f"verdict now {q.get('verdict')}")
    if o == "s1_sanity" and "fragment" in r: return "unbound molecules", "the baseline rejected a file with an unbound fragment; the cleaning step now takes neutral ones out and keeps ions: " + ("; ".join(f"{a['action']} {a.get('count', '')} {a.get('what', '')}" for a in c.get("audit", []) if a["action"] in ("removed", "kept"))[:200] or "nothing was removed")
    if o == "s1_sanity" and "occupancy" in r: return "disorder", "the baseline rejected partial occupancy; the cleaning step keeps the most occupied alternative" + (", but alternatives still overlap" if "disorder_unresolved" in fl else "")
    if o == "s1b_mofchecker": return "MOFChecker", f"MOFChecker rejected it: {r}. The new brief names overlaps, bond lengths and neighbour counts as grounds, and none applies"
    if o is None and k == "B": return "structure check", f"now rejected: {new['reason']}"
    if k == "C" and st == judge.REVIEW: return "charge rule", f"{'the baseline rejected it for its formula too' if o == 's1_sanity' else 'the baseline let the formula pass'}. {new['reason'][:1].upper()}{new['reason'][1:]}. That is a doubt, not a definite failure, so it goes to review"
    if o is None and k == "C": return "charge rule", f"now rejected: {new['reason']}"
    if o == "s2_geometry" and st == judge.PASS: return ("flexibility", "published evidence that it opens") if new.get("flex") else ("pore size", f"the table's opening is {pld:.3f} A, Zeo++ gives {p:.3f} A on the cleaned structure, on the other side of HMF's {w:.3f} A{turned}")
    if (o == "s3_stability") != (k == "G") and (o in ("s3_stability", None) and k in ("G", None)): return "stability", f"baseline: {r or 'not failed'}; now: " + (new["reason"] or f"no published breakdown at this pH. {new.get('found') or ''}".strip())
    if st == judge.OPEN: return "not assessed", new["reason"]
    return "unexplained", f"baseline {OLD.get(o, o)} {r}; now {st} at {judge.CHECKS.get(k, k)}: {new['reason']}"


COLUMNS = ["entry", "operating_case", "baseline", "baseline_reason", "now", "now_check", "now_reason", "kind", "explanation", "opening_in_table_A", "opening_now_A", "zeo_accuracy"]
def differences(s) -> tuple:
    """Every entry of the baseline against its verdict in s: (rows that differ, how often each kind occurs, openings beside the table's, how many pass)."""
    E, by = entries(), {r["path"]: r for r in s.files}; rows, pore, kinds, good = [], [], {k: Counter() for k in judge.CASE}, Counter()
    for i, path in paths().items():
        r = by[path]; j = s.rep[r["sha"]]; v, c, z, f = s.verdicts[j], s.st.get("clean", r["sha"]) | {x: y for x, y in s.fact(j).items() if x == "charge"}, s.opening.get(j), s.fits.get(j); e = E[i]; pld = float(e["pld_table_A"]) if e["pld_table_A"] is not None else None
        if z and z.get("accuracy") == "full" and pld is not None: pore.append((i, pld, z["limiting_A"]))
        for k, name in (("A", "A_as_received"), ("B", "B_neutralised")):
            new = dict(v["cases"][k], flex=v["flexibility_override"], opens=v["opens_for_smaller_guests"], missing=v["missing"], apart=v["apart"], found=s.stability(j)[k]["note"] if j in s.fits else None); kind, text = why(e[name], new, c, z, f, pld); kinds[k][kind] += 1; good[k] += new["status"] == judge.PASS
            if kind != "same" or text: rows.append(dict(entry=i, operating_case=judge.CASE[k], baseline="PASS" if e[name]["failed"] is None else f"FAIL: {OLD.get(e[name]['failed'], e[name]['failed'])}", baseline_reason=e[name]["reason"], now=new["status"], now_check=new["check"] and judge.CHECKS[new["check"]], now_reason=new["reason"], kind=kind, explanation=text, opening_in_table_A=pld, opening_now_A=z.get("limiting_A") if z else None, zeo_accuracy=z.get("accuracy") if z else None))
    return rows, kinds, pore, good


def beside(s, out) -> dict:
    """The same comparison with the verdicts of the full run, where other collections add what they know about the same crystals."""
    from . import outputs
    if not set(paths().values()) <= {r["path"] for r in s.files}: return {}
    rows, kinds, _, good = differences(s); own = json.loads(f.read_text())["passing"] if (f := out / "core2024.json").exists() else None; outputs.table(out / "core2024_full_run_differences.csv", rows, COLUMNS)
    res = dict(kinds={k: dict(v) for k, v in kinds.items()}, unexplained=sorted({r["entry"] for r in rows if r["kind"] == "unexplained"}), passing=dict(good)); prov.write_json(out / "core2024_full_run.json", res)
    outputs.text(out / "core2024_full_run.md", "\n".join(["# CoRE MOF 2024 in the full run", "", "**The same entries beside the other collections.** The comparison above judges each entry by its own file. In the full run other collections add what they know about the same crystals, for example that ions or other parts were taken out of a file, and files that repeat a structure share one verdict. "
        f"Then {good['A']} entries pass at pH 2.2 and {good['B']} at pH 7" + (f", against {own['A']['now']} and {own['B']['now']} on their own" if own else "") + f". By reason, at pH 7: {', '.join(f'{k} {v}' for k, v in kinds['B'].most_common() if k != 'same')}. Every difference from the original verdicts is explained in `validation/core2024_full_run_differences.csv`. Unexplained: {', '.join(res['unexplained']) or 'none'}.", ""])); return res


def compare(s, out) -> dict:
    """Screen the baseline's entries again and compare. s has been given exactly those files."""
    from . import main, outputs, store
    E, by = entries(), {r["path"]: r for r in s.files}; at = {i: s.rep[by[p]["sha"]] for i, p in paths().items()}
    draw = [i for i in random.Random(0).sample(sorted(E), SAMPLE) if E[i]["pld_table_A"] is not None and at[i][0] == "S"]; store.compute(s.st, "diameters", [(i, (s.db, i)) for i in sorted({at[i] for i in draw})], main.do_diameters, diameters_key(), s.workers, s.limits["zeo_s"]); full = dict(s.st.all("diameters", {at[i] for i in draw})); drawn = [(i, float(E[i]["pld_table_A"]), full[at[i]]["limiting_A"]) for i in draw if "limiting_A" in full[at[i]]]
    rows, kinds, pore, _ = differences(s)
    outputs.table(out / "core2024_differences.csv", rows, COLUMNS); outputs.table(out / "core2024_pore_sizes.csv", [dict(entry=i, chosen_because=w, table_A=a, zeo_now_A=b, difference_A=b - a) for w, L in (("random draw", drawn), ("close to a limit", pore)) for i, a, b in L])
    d = sorted(abs(b - a) for _, a, b in drawn); far = [(i, a, b) for i, a, b in drawn if abs(a - b) > 0.1]; near = sorted(abs(b - a) for _, a, b in pore); n = len(E); P = {k: (sum(E[i][x]["failed"] is None for i in E), sum(s.verdicts[s.rep[by[p]["sha"]]]["cases"][k]["status"] == judge.PASS for p in paths().values())) for k, x in (("A", "A_as_received"), ("B", "B_neutralised"))}
    res = dict(entries=n, kinds={k: dict(v) for k, v in kinds.items()}, unexplained=sorted({r["entry"] for r in rows if r["kind"] == "unexplained"}), pores_compared=len(d), median_difference_A=d[len(d) // 2] if d else None, within_0_01_A=sum(x <= 0.01 for x in d), within_0_1_A=sum(x <= 0.1 for x in d), far=far, near_a_limit=len(near), near_a_limit_within_0_1_A=sum(x <= 0.1 for x in near), passing={k: dict(baseline=a, now=b) for k, (a, b) in P.items()}); prov.write_json(out / "core2024.json", res); outputs.text(out / "core2024.md", words(res)); return res


def words(r) -> str:
    from .report import md
    K = sorted({k for v in r["kinds"].values() for k in v}, key=lambda k: (k != "same", k)); L = ["# CoRE MOF 2024 against the baseline", "", f"**CoRE MOF 2024.** All {r['entries']:,} entries of the original screen were read again from their CIFs and put through the new checks. The original pipeline passed {r['passing']['A']['baseline']} at pH 2.2 and {r['passing']['B']['baseline']} at pH 7; the new checks pass {r['passing']['A']['now']} and {r['passing']['B']['now']}. The two are **not the same**, because the brief for this command changed several rules. Limits were not moved to bring them together.", "",
         *md(["reason", "pH 2.2", "pH 7"], [[{"same": "same verdict"}.get(k, k), r["kinds"]["A"].get(k, 0), r["kinds"]["B"].get(k, 0)] for k in K]), f"Every differing entry is listed with its explanation in `validation/core2024_differences.csv`. Unexplained: {', '.join(r['unexplained']) or 'none'}.", ""]
    if r["pores_compared"]: L += [f"Pore sizes: {r['pores_compared']} entries drawn at random were run through Zeo++ at full accuracy and compared with the limiting diameter CoRE tabulates. Median difference {r['median_difference_A']:.4f} A; {r['within_0_01_A']} agree within 0.01 A and {r['within_0_1_A']} within 0.1 A. Of the {r['near_a_limit']} entries whose opening lies close to one of the limits, {r['near_a_limit_within_0_1_A']} agree within 0.1 A." + (f" Further apart: {', '.join(f'{i} ({a:.2f} in the table, {b:.2f} now)' for i, a, b in r['far'][:12])}." if r["far"] else ""), ""]
    return "\n".join(L)


def second(s, rows, out) -> dict:
    """The sample of hMOF: verdicts, and Zeo++'s diameters beside those the database tabulates."""
    from . import main, outputs, store
    m = json.loads((s.root / rows[0]["path"]).with_name("manifest.json").read_text()); tab = {f["file"]: f for f in m["files"]}; ids = sorted({s.rep[r["sha"]] for r in rows}); k = diameters_key(); store.compute(s.st, "diameters", [(i, (s.db, i)) for i in ids if i[0] == "S"], main.do_diameters, k, s.workers, s.limits["zeo_s"]); z = dict(s.st.all("diameters", set(ids))); L = []
    for r in rows:
        i = s.rep[r["sha"]]; v = s.verdicts[i]; t = tab[r["name"]]["table"]; a, b = t["pld"], z.get(i, {}).get("limiting_A"); L.append(dict(entry=tab[r["name"]]["name"], structure=i, overall=v["status"], at=v["check"] and judge.CHECKS[v["check"]], reason=v["reason"], pH_7=v["cases"]["B"]["status"], limiting_in_table_A=a, limiting_now_A=b, difference_A=b - a if None not in (a, b) else None, largest_in_table_A=t["lcd"], largest_now_A=z.get(i, {}).get("largest_cavity_A")))
    outputs.table(out / "second_database.csv", L); d = sorted(abs(x["difference_A"]) for x in L if x["difference_A"] is not None); n = Counter(x["overall"] for x in L); made = Counter(r["made"] for r in rows)
    big = sorted(abs(x["largest_now_A"] - x["largest_in_table_A"]) for x in L if None not in (x["largest_now_A"], x["largest_in_table_A"])); res = dict(entries=len(L), unique=len(ids), status=dict(n), median_difference_A=d[len(d) // 2] if d else None, largest_difference_A=d[-1] if d else None, compared=len(d), cavity_median_difference_A=big[len(big) // 2] if big else None, cavity_largest_difference_A=big[-1] if big else None, cavities_within_half_a_step=sum(x <= 0.25 for x in big), limiting_within_half_a_step=sum(x <= 0.25 for x in d)); prov.write_json(out / "second_database.json", res)
    outputs.text(out / "second_database.md", "\n".join(["# Second open database", "", f"**hMOF.** {m['database']}, version {', '.join(m['mofdb_version'])}, read on {m['fetched']}; {m['size_of_database']}. Licence: none stated on the pages read; the site asks to be cited. {len(L)} entries were drawn at random (seed {m['seed']}) and fetched one by one; the database itself was not downloaded. {len(ids)} distinct structures, {made.get('hypothetical', 0)} hypothetical, {made.get('made', 0)} made.", "",
        f"Verdicts: {', '.join(f'{v} {k}' for k, v in n.items())}. The database tabulates pore sizes of its own; they were used only for this comparison. {STEPS} **Largest cavities agree:** median difference {res['cavity_median_difference_A']:.2f} A, {res['cavities_within_half_a_step']} of {len(big)} within half a step. **Limiting diameters do not:** median {res['median_difference_A']:.2f} A, largest {res['largest_difference_A']:.2f} A, {res['limiting_within_half_a_step']} of {len(d)} within half a step, and the table's value is mostly the larger one. The pages read do not say how the table was computed, so this difference stays **unexplained**. Zeo++ as used here reproduces CoRE MOF 2024's limiting diameters. `validation/second_database.csv` lists every entry.", ""])); return res


STEPS = "All tabulated values of this sample end in .25 or .75: they come in steps of 0.5 A, so agreement within half a step, 0.25 A, is as good as this check gets."


def diameters_key() -> str:
    from .settings import key
    return key(pores.zeo, pores.careful, pores.hide, pores.diameters, prov.sha256(pores.ZEO))
