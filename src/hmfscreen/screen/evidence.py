"""What has been published about a framework: does it survive the feed, does it open for a molecule of HMF's size, and has HMF uptake been measured?

Evidence belongs to a framework, not to a file. Each framework with evidence has a reference CIF; every structure with the
same bond graph that closes into the same net (nets.py), whatever collection it came from, gets the same evidence. Without evidence of its own a
framework fails only if its metal-linker class is reported to break down at that pH; everything else is unknown.
"""
from __future__ import annotations
import functools, json, re
from .. import db, framework, identity, prov, stability
from . import clean, ends, nets
from .settings import CASES, cfg, key

NONE = dict(call="unknown", evidence="none", pH_tested=None, doi=None, access=None, note="No published evidence was found for this framework or its metal-linker class.")
LEVEL = dict(this_framework="the exact MOF", same_series="the same framework family", metal_linker_class="a related metal-linker class", none="none")


def count(facts, nets) -> int:
    """Interpenetrating nets belong to a three-dimensional framework. How many layers, chains or cages a cell holds only says how they are stacked."""
    return nets if facts["rank"] == 3 else 1


def loose(facts) -> tuple | None:
    """The bond graph without unbound species and terminal ligands, and the number of interpenetrating nets. Polymorphs share it; nets.py tells them apart."""
    return (facts["core"], count(facts, facts["nets"])) if facts.get("core") else None


def place() -> dict:
    """Name of every framework with evidence -> project path of its reference CIF."""
    out = {f["name"]: db.cif(f["coreid"]) for f in prov.cfg("stability")["frameworks"]}
    out.update({b["name"]: db.cif(b["coreid"]) for b in prov.cfg("benchmark")["frameworks"] if b.get("coreid")}); out.update({f["name"]: db.cif(f["coreid"]) for f in prov.cfg("flexible")["frameworks"]}); out.update({n: r["path"] for n, r in (cfg().get("references") or {}).items()}); return out


def references(st) -> dict:
    """Name -> what identifies the framework, read once from the reference CIFs and kept in the store."""
    k = key(clean, framework, identity, nets, ends); out = {}
    for name, path in place().items():
        p = prov.ROOT / path; i = f"{path}@{prov.sha256(p)[:16]}"; r = st.get("reference", i) if st.keys("reference").get(i) == k else None
        if r is None:
            r = clean.process(p.read_bytes()); a, b = r.pop("cif"), r.pop("calc"); n = ends.look(b or a).get("net")
            if n: r |= dict(core=n["core"], nets=n["nets"])
            r["net"] = n or nets.framework(b or a); st.put("reference", [(i, k, r)])
        n = r["net"]; out[name] = dict(core=(n["core"], count(r, n["nets"]), n["net"]), loose=loose(r), elements=set(r["elements"]) - {"H"})
    return out


@functools.lru_cache
def tables() -> tuple:
    s = prov.cfg("stability"); return s, {x["doi"].lower(): x for x in [*s["papers"], *s["screen_papers"]]}, {f["name"]: f for f in s["frameworks"]} | s["not_in_the_database"]


def names(refs) -> dict:
    """core -> names of the frameworks with evidence that have it."""
    out = {}
    for n, r in refs.items(): out.setdefault(r["core"], []).append(n)
    return out


def flexible(refs) -> dict:
    """core -> published evidence that a molecule as large as HMF gets into the pores although the rigid crystal is too narrow."""
    return {refs[f["name"]]["core"]: f for f in [*prov.cfg("flexible")["frameworks"], *(cfg().get("flexible") or [])] if f["name"] in refs}


@functools.lru_cache
def openers() -> dict:
    """DOI -> what a paper says about its framework opening or breathing, where it shows this only for guests smaller than HMF."""
    return {m["doi"].lower(): m for m in cfg().get("flexible_for_smaller_guests") or []}


def opens(r, facts) -> dict:
    """That statement for one source file, if it was made about frameworks of its metals and about this file."""
    m = openers().get((r["doi"] or "").lower()) or {}; return m if (not m.get("metals") or set(m["metals"]) & set(facts.get("metals") or ())) and (not m.get("files") or r["name"].lower().startswith(tuple(x.lower() for x in m["files"]))) else {}


def proportions(formula) -> tuple:
    """Every element but hydrogen and oxygen, per metal atom. Files of one crystal differ in how many hydrogens and how much water they show."""
    n = {e: int(k or 1) for e, k in re.findall(r"([A-Z][a-z]?)(\d*)", formula or "")}; m = sum(k for e, k in n.items() if e not in framework.NONMETAL) or 1
    return tuple(sorted((e, round(k / m, 3)) for e, k in n.items() if e not in ("H", "O")))


def crystal(ref) -> str:
    """The crystal structure determination a file belongs to: its CSD refcode, or its article's file name without what a collection did to it."""
    return re.sub(r"(_(ASR|FSR|ION|ion|pacman))+$", "", ref or "")


STRIPS = re.compile(r"[_\[]ASR(?![a-z])")          # "all solvent removed", in the file names of the CoRE MOF databases


def strips(r) -> bool:
    """Does the collection take bound solvent, and with it other ligands on one metal, out of this file?"""
    return bool(STRIPS.search(r["name"])) or any(x in (r["label"] or "") for x in ("all solvent removed", ";bound solvent"))


def size(facts) -> float:
    """Atoms other than hydrogen per metal atom."""
    n = {e: int(k or 1) for e, k in re.findall(r"([A-Z][a-z]?)(\d*)", facts["formula"] or "")}; return sum(k for e, k in n.items() if e != "H") / (sum(k for e, k in n.items() if e not in framework.NONMETAL) or 1)


def versions(files, core) -> tuple:
    """({core: the core that stands for it}, {(crystal, core): a file of that crystal which holds more}). Two files of one crystal can differ in a ligand that a collection took off the metal, in what was
    made of disorder, or in hydrogens, but it is one framework. The fullest version stands for it. A version that is a framework in its own right stays one: the only version of some crystal, in a file from
    which nothing bound was taken. An example is the parent of a series that differs in the amine on its metals. files: (structure, source file, facts)."""
    S, kept, up, more = {}, set(), {}, {}
    def top(c):
        while c in up: c = up[c]
        return c
    for i, r, f in files:
        if (r["label"] or "").startswith("metal replaced") or not (x := crystal(r["ref"])) or not (c := core(i)): continue
        v = S.setdefault(x, {}); s = round(size(f), 3); v[c] = min(v.get(c, (s, r)), (s, r), key=lambda t: t[0])
        if not strips(r): kept.add((x, c))
    alone = {c for x, v in S.items() if len(v) == 1 for c in v if (x, c) in kept}
    for x, v in sorted(S.items()):
        head = max(v, key=lambda c: (v[c][0], str(c)))
        for c in sorted(v, key=str):
            if c != head and c not in alone and c not in up and top(head) != c: up[c] = head
            if v[c][0] < v[head][0]: more[x, c] = v[head][1]
    return {c: top(c) for c in up}, more


COD = prov.ROOT / "data/cod/compared.json"


@functools.lru_cache
def compared() -> dict:
    """{crystal: what the Crystallography Open Database holds for it}. bin/cod_check.py looks this up for frameworks that rank high; an entry counts as the same crystal if its cell, metals and proportions agree."""
    return json.loads(COD.read_text())["crystals"] if COD.exists() else {}


def one_crystal(files, core) -> dict:
    """{core: the core that stands for it}. A file that lacks hydrogens looks like another framework than the complete one. Entries of one CSD refcode family are
    determinations of one compound, so they are one framework if they have the same net, as many nets, and the same elements per metal apart from hydrogen and
    oxygen. files: (structure, refcode, facts)."""
    g, up = {}, {}
    def top(k):
        while up.get(k, k) != k: k = up[k]
        return k
    for i, ref, f in files:
        if (c := core(i)) and re.fullmatch(r"[A-Z]{6}(\d\d)?", ref or ""): g.setdefault((ref[:6], c[1], c[2], proportions(f["formula"])), set()).add(c)
    for v in g.values():
        a, *more = sorted({top(k) for k in v})
        for b in more: up[b] = a
    return {k: top(k) for k in up}


def opening_frameworks(files, core) -> dict:
    """core -> that statement. files: (structure, source file, facts); core: what identifies the framework of a structure."""
    out = {}
    for i, r, f in files:
        if (m := opens(r, f)) and (c := core(i)): out.setdefault(c, m)
    return out


def elements_of_flexible(refs) -> list:
    """The elements of each known flexible framework, without hydrogen."""
    k = flexible(refs); return [r["elements"] for r in refs.values() if r["core"] in k]


def said(doi, facts) -> dict:
    """What the paper that reports a structure says about stability. Nothing if it said so only about its frameworks with other metals."""
    p = tables()[1].get((doi or "").lower()) or {}; return p if not p.get("metals") or set(p["metals"]) & set(facts.get("metals") or ()) else {}


def own(doi, facts) -> bool:
    """Does the paper that reports this structure also test its stability?"""
    return said(doi, facts).get("scope") == "same"


def by_paper(files, core) -> dict:
    """core -> statements of the papers that report the framework and test its stability. files: (structure, DOI, facts); core: what identifies the framework of a structure."""
    out = {}
    for i, d, f in files:
        if own(d, f) and (c := core(i)): out.setdefault(c, {})[d.lower()] = said(d, f)
    return {c: [p for _, p in sorted(v.items())] for c, v in out.items()}


def agreed(P, case) -> dict | None:
    """One statement from all papers that tested a framework themselves. Breakdown in one and survival in another makes it contested."""
    P = [p for p in P if p[case]]; bad, good = [p for p in P if p[case] == "degrades"], [p for p in P if p[case] != "degrades"]
    if bad and good: return bad[0] | {case: "contested"} | dict(note=f"{bad[0]['note']} Against that: {good[0]['note']} ({good[0]['doi']})")
    return next((p for p in P if p[case] == "supported"), P[0] if P else None)


def metals_of(facts) -> tuple:
    """The class rules, the framework's metals and charge as those rules read them, and the metals found to be in a lower state."""
    c = tables()[0]["classes"]; q = {k: 0 for k in ("metal_charge_required", "bare_oxygens")} | facts["charge"]; m = [e for e, n in facts["metals"].items() for _ in range(n)]
    return c, m, q, c["variable"] if "metal_charge_required" in facts["charge"] and stability.reduced(m, q, c) else ()


def rings_matter(facts) -> bool:
    c, _, _, low = metals_of(facts); return stability.rings_matter(facts["linkages"], c, low)


def metal_class(facts) -> str:
    c, m, q, low = metals_of(facts)
    if stability.zinc_oxide(facts["linkages"], m, q): return "zinc_oxide_cluster_carboxylate"
    return stability.classify(facts["linkages"], c, low, facts.get("rings"))


def under(e) -> dict:
    """Temperature and exposure time of a test, where what was read gives them."""
    return dict(T=e.get("T"), time=e.get("time"))


def stable(facts, case, called, paper, doi=None) -> dict:
    """The stability call for one feed. called: names from names(refs)[core]. paper: this framework's statements from by_paper()."""
    s, papers, known = tables(); w = CASES[case]; k = metal_class(facts)
    for n in called:
        if n in known and w in known[n]: return dict(stability.entry(known[n][w]), **under(known[n][w]), material=n, metal_linker_class=k)
    p = agreed(paper or [], case) or said(doi, facts)
    if p and p[case]: return dict(call=p[case], evidence="this_framework" if p["scope"] == "same" else "same_series", pH_tested=p["pH"], doi=p["doi"], access="abstract", note=p["note"], **under(p), material="the framework of that paper", metal_linker_class=k)
    r = stability.by_class(k, s, w); kind = k.replace("_", " ") + "s"
    if r["call"] == "degrades": return dict(r, **under(s["classes"]["rules"][k]), material=kind, metal_linker_class=k)
    # A class that usually survives says nothing about this member of it, so the answer stays unknown.
    return dict(NONE, note=r["note"] if r["call"] == "unknown" else f"No test of this framework was found. Its class, {kind}, counts as {r['call']} ({r['doi']}), which is a pointer and no evidence for this one. {r['note']}", material=None, metal_linker_class=k)


APPLIES = dict(this_framework="yes, the screened framework itself was tested", same_series="in part, a sister framework was tested", metal_linker_class="no, a rule for the class of metal and linker")


def findings(rows) -> list:
    """Every published finding used in a run, once, with its conditions and how many structures it was used for. rows: (structure, framework, {case: result of stable()})."""
    out = {}
    for i, core, S in rows:
        for a, q in S.items():
            if q["evidence"] == "none" or not q["doi"]: continue
            r = out.setdefault((q["doi"], q["material"], a, q["call"]), dict(doi=q["doi"], material_investigated=q["material"], evidence_level=LEVEL[q["evidence"]], directly_applicable=APPLIES[q["evidence"]], operating_condition="pH 2.2" if a == "A" else "pH 7", call=q["call"],
                pH_of_the_test=q["pH_tested"] if q["pH_tested"] is not None else "not stated in what was read", temperature=q.get("T") or "not stated in what was read", exposure_time=q.get("time") or "not stated in what was read", what_was_found=q["note"], how_much_was_read=(q["access"] or "").replace("_", " "), structures=set(), frameworks=set())); r["structures"].add(i); r["frameworks"].add(core)
    return [r | dict(structures=len(r["structures"]), frameworks=len(r["frameworks"])) for r in sorted(out.values(), key=lambda r: (-len(r["frameworks"]), r["doi"], r["operating_condition"]))]


def told(S) -> str:
    """The stability evidence for both feeds in words, said once where it is the same."""
    word = dict(degrades="published breakdown", supported="published evidence that it survives", contested="published evidence disagrees", unknown="unknown"); say = lambda k, q: f"{k}: {word[q['call']]}" + (f", for {LEVEL[q['evidence']]}" if q["evidence"] != "none" else "") + "."; a, b = S["A"], S["B"]
    return f"{say('pH 2.2', a)} {say('pH 7', b)} {a['note']}" if a["note"] == b["note"] else f"{say('pH 2.2', a)} {a['note']} {say('pH 7', b)} {b['note']}"
