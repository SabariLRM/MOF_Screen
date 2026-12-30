"""The pilot, the checks it has to pass before all supplied structures are screened, and the checks after the full run.

The pilot takes 20 structures, one from every collection first, then one from every part of every collection, drawn at random within a
part with a fixed seed. Whether a structure is likely to pass plays no part. Beside it run the 1,472 entries of the original CoRE MOF 2024 screen and
the sample of the second open database, both as validation. The gate asks whether the software and the data can be trusted,
not whether the result is welcome.
"""
from __future__ import annotations
import json, math, random, subprocess, sys, time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from .. import db, prov
from . import baseline, discover, evidence, heavy, judge, outputs, pores, protect, report, store
from .settings import cfg, key, limit, say

FAILURES = 0.10          # share of pilot structures that may be lost to tools; a judgement call


def sample(s, n) -> tuple:
    """Files of the first n distinct structures in the pilot's drawing order, and the order itself."""
    from .main import choose
    order = choose(s.files, n, cfg()["pilot"]["seed"]); take = min(n, len(order))
    while True:
        rows = order[:take]; s.read(rows); s.group(rows)
        if len(s.of) >= n or take >= len(order): break
        take = min(len(order), take + n - len(s.of))
    return rows, [dict(drawn=k, dataset=r["dataset"], part=r["part"], file=r["path"], structure=s.rep[r["sha"]]) for k, r in enumerate(rows, 1)]


def reconcile(s, rows) -> list:
    """Everything that must add up. Returns what does not."""
    bad = []; V = s.verdicts; ok = set(outputs.STATUS)
    if {s.rep.get(r["sha"]) for r in rows} != set(V): bad.append("some files have no verdict, or some verdicts no file")
    if sum(len(s.of[i]) for i in V) != len(rows): bad.append("the source files of all structures do not add up to the files given")
    if odd := [i for i, v in V.items() if v["status"] not in ok or any(x["status"] not in ok for x in v["cases"].values())]: bad.append(f"no valid status: {odd[:3]}")
    for k in judge.CASE:
        for g in outputs.gates(s, k):
            if g["entering"] != g["passing"] + g["failing"] + g["review"] + g["not_assessed"] or g["entering"] + g["skipped"] != len(V): bad.append(f"check {g['check']} at {judge.CASE[k]} does not add up")
    if [r["rank"] for r in s.ranking] != list(range(1, len(s.ranking) + 1)): bad.append("the ranks are not 1 to n")
    a = {i for i, v in V.items() if v["status"] == judge.PASS}; b = {j for r in [*s.ranking, *s.unranked] for j in (r["id"], *r["others"])}
    if a != b: bad.append(f"{len(a ^ b)} structures are passing but not in the ranking, or the other way round")
    return bad


def originals(s, rows) -> list:
    """Source files whose content is no longer what the manifest says."""
    with ThreadPoolExecutor(8) as ex: h = list(ex.map(lambda r: discover.sha(s.root / r["path"]) if (s.root / r["path"]).exists() else None, rows))
    return [r["path"] for r, x in zip(rows, h) if x != r["sha"]]


def again(s, n=3) -> tuple:
    """Repeat the calculations of a few structures and compare with what is stored: how many were repeated in each stage, and those that differ."""
    from . import main
    bad, done = [], Counter()
    for stage, work in (("opening", main.do_opening), ("net", main.do_net), ("fit", main.do_fit), ("hold", main.do_hold), ("contacts", main.do_contacts), ("room", main.do_room), ("acid", main.do_acid), ("geometry", main.do_geometry),
                        ("rings", main.do_rings), ("grip", main.do_grip), ("skeleton", main.do_skeleton), ("balance", main.do_balance), ("bare", main.do_bare), ("bare_oxygens", main.do_bare_oxygens), ("without_metal", main.do_without_metal), ("on_metals", main.do_on_metals), ("eqeq", main.do_eqeq), ("water_sites", lambda j: main.do_settle((*j, "pacman")))):
        have = s.st.keys(stage)
        for i in [i for i in sorted(s.fits) if i in have][:n]:
            a = s.st.get(stage, i)
            if a is None or "not_assessed" in a: continue
            a.pop("seconds", None); b = json.loads(json.dumps(work((s.db, i)), default=float)); done[stage] += 1
            if a != b: bad.append(f"{stage} of {i}")
    return done, bad


def odd(s) -> list:
    """Values no crystal can have."""
    bad = []
    for r in [*s.ranking, *s.unranked]:
        g, w = r["props"]["geometry"], r["props"]["water"]
        if "density_g_cm3" in g and not (0.05 < g["density_g_cm3"] < 12 and 0 <= g["void_fraction"] <= 1 and g["surface_m2_g"] >= 0 and g["largest_cavity_A"] + 1e-3 >= g["cavity_on_path_A"] >= g["limiting_A"] - 1e-3): bad.append(f"{r['id']}: geometry")
        if r["room"] is not None and r["room"] < 0 or (r["dry"] is not None and not math.isfinite(r["dry"])): bad.append(f"{r['id']}: packing or water")
        m = s.fact(r["id"]); c = s.st.get("clean", s.sha_of[r["id"]]); rho = c["mass"] / c["volume"] * 1.66053907
        if "density_g_cm3" in g and abs(g["density_g_cm3"] - rho) > 0.02 * rho: bad.append(f"{r['id']}: Zeo++'s density {g['density_g_cm3']:.3f} is not that of the cleaned cell, {rho:.3f}")
    return bad


def tests() -> tuple:
    r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-x", "tests/test_screen.py", "-p", "no:cacheprovider"], cwd=prov.ROOT, capture_output=True, text=True); L = r.stdout.strip().splitlines() or ["no output"]; return r.returncode == 0, "; ".join([L[-1], *(x for x in L if x.startswith(("FAILED", "ERROR")))])


def state(s) -> str:
    """What the pilot's verdict rests on: every stage's key, the checks' own code, the settings, and the files drawn."""
    from .. import stability
    from . import clean, main, order, outputs as o, props, warn
    return key(s.key, judge, evidence, stability, order, warn, main, main.lattice, o, props, clean, baseline, cfg(), evidence.compared(), prov.cfg("stability"), prov.cfg("benchmark"), [r["sha"] for r in main.choose(s.files, cfg()["pilot"]["structures"], cfg()["pilot"]["seed"])[:40]])


def validation(s) -> dict | None:
    """The original CoRE MOF 2024 entries and the second database, screened as far as the verdict."""
    here = {r["path"] for r in s.files}; core = set(baseline.paths().values()); v = s.out / "validation"; two = [r for r in s.files if r["dataset"] == baseline.SECOND]; res = {}
    if core <= here: rows = [r for r in s.files if r["path"] in core]; say(f"validation: {len(rows)} entries of the original screen"); s.read(rows); s.group(rows); s.evidence(); s.check(); res["core"] = baseline.compare(s, v)
    if two: s.read(two); s.group(two); s.evidence(); s.check(); res["second"] = baseline.second(s, two, v)
    return res


def pilot(s) -> bool:
    """Run the pilot and its gate, unless the same pilot has passed before."""
    k = state(s); old = s.st.get("gate", "pilot")
    if old and old["passed"] and s.st.keys("gate").get("pilot") == k: say("the pilot passed before and nothing it rests on has changed"); return True
    out = s.out / "pilot"; val = validation(s); rows, drawn = sample(s, cfg()["pilot"]["structures"]); outputs.table(out / "selection.csv", drawn); c = s.run(rows, "pilot"); heavy.run(s, 0, out, cfg()["heavy"]["pilot_hours"], pilot=True); outputs.write(s, rows, out, "pilot")
    ok, said = tests(); lost = [i for i, v in s.verdicts.items() if v["status"] == judge.OPEN and "disorder" not in str(v["reason"]) and "alternative atom" not in str(v["reason"])]; allowed = math.floor(FAILURES * len(s.verdicts)); core = (val or {}).get("core")
    C = [("software tests", ok, said), ("HMF, the acids and water are the molecules named", bool(s.molecules) and not s.unavailable, ", ".join(f"{n} {'verified' if v['verified'] else 'NOT verified'}" for n, v in s.molecules.items())), ("files, structures and checks add up", not (b := reconcile(s, rows)), "; ".join(b) or f"{len(rows)} files, {len(s.verdicts)} structures"), ("a repeated calculation gives the same result", not (b := (r := again(s))[1]), "; ".join(b) or f"{sum(r[0].values())} results of {len(r[0])} stages ({', '.join(k.replace('_', ' ') for k in r[0])}) calculated again, all identical"),
         ("no impossible values", not (b := odd(s)), "; ".join(b[:5]) or "geometry, density, packing and water affinity checked"), ("tools worked", len(lost) <= allowed, f"{len(lost)} of {len(s.verdicts)} structures lost to a tool or time limit, {allowed} allowed (a judgement call)"),
         ("source files unchanged", not (b := originals(s, rows)), "; ".join(b[:3]) or f"{len(rows)} files hashed again"), ("protected UMA and CP2K files unchanged", not (b := protect.changed()), "; ".join(b) or "all recorded SHA-256 match"), ("baseline results unchanged", not (b := protect.changed("baseline")), "; ".join(b[:5]) or "all recorded SHA-256 match"),
         ("the store is intact", (q := s.st.db.execute("PRAGMA integrity_check").fetchone()[0]) == "ok", q)]
    if core: C += [("every difference from the CoRE MOF 2024 baseline is explained", not core["unexplained"], f"{sum(v for k, v in core['kinds']['A'].items() if k != 'same')} entries differ at pH 2.2, unexplained: {', '.join(core['unexplained'][:5]) or 'none'}"), ("CoRE MOF 2024's pore sizes are reproduced", core["pores_compared"] > 0 and core["median_difference_A"] <= 0.01, f"median difference {core['median_difference_A']:.4f} A over {core['pores_compared']} entries")]
    passed = all(x[1] for x in C); rec = dict(passed=passed, checks=[dict(check=a, passed=bool(b), detail=d) for a, b, d in C], finished=time.strftime("%Y-%m-%d %H:%M"), structures=len(s.verdicts)); s.st.put("gate", [("pilot", k, rec)]); prov.write_json(out / "quality_gate.json", rec)
    outputs.text(out / "quality_gate.md", "\n".join(["# Quality gate of the pilot", "", f"**{'Passed' if passed else 'NOT passed'}**, {rec['finished']}. {__doc__.strip().split(chr(10) * 2)[1]}", "", *(f"- {'pass' if b else '**FAIL**'}: {a}. {d}" for a, b, d in C), "", "The selection is in `selection.csv`.", ""])); say("\n".join(f"  {'pass' if b else 'FAIL'}: {a}: {d}" for a, b, d in C)); return passed


def twins(s, n, rng) -> tuple:
    """Files that count as duplicates take the pore verdict of one of them. Here a random sample of those close to a limit is measured on its own: how many, and (structure, the one that stands for it, shared verdict, own verdict) where the two differ."""
    from . import main
    L = sorted({(c, i) for h, i in s.rep.items() if (c := s.facts[h].get("cid")) and c != i and s.opening.get(i, {}).get("accuracy") == "full"}); L = rng.sample(L, min(n, len(L)))
    store.compute(s.st, "diameters", [(c, (s.db, c)) for c, _ in L], main.do_diameters, baseline.diameters_key(), s.workers, s.limits["zeo_s"]); own = dict(s.st.all("diameters", {c for c, _ in L}))
    got = [(c, i, s.opening[i]["verdict"], pores.settle(own[c]["limiting_A"], 0.0, 0.0)) for c, i in L if "limiting_A" in own.get(c, {})]; return len(got), [x for x in got if x[2] != x[3]]


def do_normal(job):
    """The opening of a framework with its hydrogens at the bond lengths that neutron diffraction finds."""
    a = heavy.normal(pores.load(store.reader(job[0]).cif(job[1])).atoms); a.info.clear(); return pores.diameters(db.cif_text(a), "full")


def hydrogens(s, n, rng) -> tuple:
    """Zeo++ takes hydrogens where the file has them, and X-rays place them too close to their atoms. How many ranked frameworks pass by less than 0.3 A, how many of these a random sample measured again with
    normal bond lengths, and which of those would be narrower than HMF."""
    w = pores.width(); near = sorted(r["id"] for r in s.ranking if w <= s.opening[r["id"]]["limiting_A"] < w + 0.3); L = rng.sample(near, min(n, len(near)))
    store.compute(s.st, "diameters_normal", [(i, (s.db, i)) for i in L], do_normal, key(do_normal, heavy.normal, heavy.XH, baseline.diameters_key()), s.workers, s.limits["zeo_s"]); got = {i: x["limiting_A"] for i, x in s.st.all("diameters_normal", set(L)) if "limiting_A" in x}
    return len(near), len(got), [i for i in L if got.get(i, w) < w]


def final(s) -> dict:
    """After the full run: counts, protected files, every original, and a random sample of verdicts that rested on a quick Zeo++ value."""
    from . import main
    rng = random.Random(1); quick = sorted(i for i, z in s.opening.items() if z.get("accuracy") in ("quick", "S4")); take = rng.sample(quick, min(300, len(quick))); store.compute(s.st, "diameters", [(i, (s.db, i)) for i in take], main.do_diameters, baseline.diameters_key(), s.workers, s.limits["zeo_s"])
    full = dict(s.st.all("diameters", set(take))); wrong = [i for i in take if "limiting_A" in full[i] and pores.settle(full[i]["limiting_A"], 0.0, 0.0) != s.opening[i]["verdict"]]; tried = sum("limiting_A" in full[i] for i in take)
    beside = baseline.beside(s, s.out / "validation")
    r = dict(finished=time.strftime("%Y-%m-%d %H:%M"), core2024_unexplained=beside.get("unexplained"), does_not_add_up=reconcile(s, s.files), protected_changed=protect.changed(), baseline_changed=protect.changed("baseline"), originals_changed=originals(s, s.files), originals_checked=len(s.files), quick_verdicts_repeated=tried, quick_verdicts_wrong=wrong, duplicates_measured_alone=(t := twins(s, 300, rng))[0], duplicates_with_another_verdict_alone=t[1], passing_by_less_than_0_3_A=(h := hydrogens(s, 300, rng))[0], measured_with_normal_hydrogens=h[1], narrower_than_HMF_then=h[2]); prov.write_json(s.out / "integrity.json", r)
    line = lambda ok, a, b: f"- {'pass' if ok else '**FAIL**'}: {a if ok else b}"
    outputs.text(s.out / "integrity.md", "\n".join(["# Integrity after the full run", "", r["finished"], "", line(not r["does_not_add_up"], "files, structures, checks and ranks add up", "; ".join(r["does_not_add_up"])), line(not r["protected_changed"], "UMA's code, weights and geometries and the CP2K inputs and outputs have the recorded SHA-256", ", ".join(r["protected_changed"])),
        line(not r["baseline_changed"], "the baseline results have the recorded SHA-256", ", ".join(r["baseline_changed"][:10])), line(not r["originals_changed"], f"all {r['originals_checked']:,} source CIFs hashed again, none changed", ", ".join(r["originals_changed"][:10])), line(not wrong, f"{tried} random structures settled by a quick Zeo++ value were run again at full accuracy, and every verdict stood", f"{len(wrong)} of {tried} quick verdicts were wrong: {', '.join(wrong[:10])}"), *([line(not beside["unexplained"], "every entry of the original screen has its old verdict or a reason why not (`validation/core2024_full_run_differences.csv`)", ", ".join(beside["unexplained"][:10]))] if beside else []), f"- note: {report.shared(r)}", f"- note: {report.short_bonds(r)}", ""])); say((s.out / "integrity.md").read_text()); return r
