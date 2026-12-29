"""What has been published about a framework: does it survive the feed, does it open for a molecule of HMF's size, and has HMF uptake been measured?

Evidence belongs to a framework, not to a file. Each framework with evidence has a reference CIF; every structure with the
same bond graph that closes into the same net (nets.py), whatever collection it came from, gets the same evidence. Without evidence of its own a
framework fails only if its metal-linker class is reported to break down at that pH; everything else is unknown.
"""
from __future__ import annotations
import functools, itertools, json, re
from collections import Counter
import networkx as nx
from scipy.spatial import cKDTree
from .. import db, framework, identity, prov, stability
from . import clean, ends, grip, lattice, nets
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


CODE = re.compile(r"[A-Z]{6}(\d\d)?")


def family(ref) -> str:
    """The compound that a file shows: the six letters of its CSD refcode, whose digits count the determinations, or its article's file name."""
    return ref[:6] if CODE.fullmatch(ref or "") else crystal(ref)


def unnamed(ref, facts) -> tuple | None:
    """What stands for the framework where only long bonds hold a crystal together, so that it has no bond graph: the compound, and its elements apart from hydrogen."""
    return (f"{family(ref)} {''.join(e + n for e, n in re.findall(r'([A-Z][a-z]?)([0-9]*)', facts['formula'] or '') if e != 'H')}", 0, "") if ref else None


def twins(files, core, cell) -> tuple:
    """({compound: the name that it shares}, [frameworks shown by one crystal]). The supplement of a paper and the CSD entry made from it are one crystal under two names. Their files have the
    same lattice number for number (lattice.py) and the same elements per metal apart from hydrogen and oxygen. Several compounds of one paper can be refined in one cell, so they must also show the same net.
    If one is named by a refcode and the other by an article, that is not needed: one of them may hold both positions of a disordered oxygen, and then it shows another net. files: (structure, refcode or
    file name, facts), without computer models, which keep the cell of the crystal they were made from; cell: structure -> cell parameters, asked for only where more than one version is left."""
    g, up, sets = {}, {}, []
    def top(k):
        while up.get(k, k) != k: k = up[k]
        return k
    for i, ref, f in files:
        if ref and (c := core(i)): g.setdefault(proportions(f["formula"]), []).append((i, crystal(ref), c))
    for v in g.values():
        if len({n for _, n, _ in v}) < 2 or len({c for *_, c in v}) < 2: continue
        at = {i: lattice.lengths(c) if (c := cell(i)) else None for i in {i for i, *_ in v}}; q = [x for x in v if at[x[0]] is not None]; one = nx.Graph()
        for a, b in cKDTree([at[x[0]] for x in q]).query_pairs(lattice.AGREE, p=float("inf")) if q else ():
            (_, m, c), (_, n, d) = q[a], q[b]
            if c[1:] == d[1:] or bool(CODE.fullmatch(m)) != bool(CODE.fullmatch(n)): one.add_edge(a, b)
            m, n = sorted((top(family(m)), top(family(n))), key=lambda x: (not CODE.fullmatch(x), x))
            if c[1:] == d[1:] and m != n: up[n] = m
        sets += [x for h in nx.connected_components(one) if len(x := {q[a][2] for a in h}) > 1]
    return {k: top(k) for k in up}, sets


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


def named_in_paper(doi, facts) -> str | None:
    """The name that the paper of a crystal structure gives the framework (config/screen.yaml#names_in_papers). For the tables only: evidence is never looked up by it."""
    if not doi or not facts.get("formula"): return None
    p, m = dict(proportions(facts["formula"])), set(facts["metals"])
    fits = lambda x: x["doi"] == doi.lower() and m == set(x.get("metals", m)) and set(x.get("has", ())) <= set(p) and not set(x.get("lacks", ())) & set(p) and abs(p.get("C", 0) - x.get("carbon_per_metal", p.get("C", 0))) < 0.3 and facts["nets"] == x.get("nets", facts["nets"])
    return next((x["name"] for x in cfg().get("names_in_papers") or () if fits(x)), None)


COD = prov.ROOT / "data/cod/compared.json"


@functools.lru_cache
def compared() -> dict:
    """{crystal: what the Crystallography Open Database holds for it}. bin/cod_check.py looks this up for frameworks that rank high; an entry counts as the same crystal if its cell, metals and proportions agree."""
    return json.loads(COD.read_text())["crystals"] if COD.exists() else {}


def one_crystal(files, core, same={}, sets=()) -> dict:
    """{core: the core that stands for it}. A file that lacks hydrogens looks like another framework than the complete one. Entries of one CSD refcode family are determinations of one compound, and
    twins() show one crystal. So their files show one framework if they have the same net, as many nets, and the same elements per metal apart from hydrogen and oxygen. A family does not join two versions
    if other crystals show each of them alone in a sound and complete file: then the file that links them is the one drawn wrongly. SABVUN01 is an example. It gives the benzene rings of MIL-53(Al) the
    hydrogens of cyclohexane rings, which is what CAU-13(Al) has. files: (structure, refcode or file name, facts); same, sets: from twins()."""
    g, shows, sound, up, shared = {}, {}, set(), {}, {*same, *same.values()}
    def top(k):
        while up.get(k, k) != k: k = up[k]
        return k
    for i, ref, f in files:
        if not (c := core(i)): continue
        x = same.get(n := family(ref), n); shows.setdefault(x, set()).add(c)
        if not f.get("defects") and "hydrogens_missing_on_oxygen_or_nitrogen" not in f.get("flags", ()): sound.add((x, c))
        if n in shared or CODE.fullmatch(ref or ""): g.setdefault((x, c[1], c[2], proportions(f["formula"])), set()).add(c)
    g.update(enumerate(sets)); own = Counter(c for x, v in shows.items() if len(v) == 1 for c in v if (x, c) in sound); both = Counter(frozenset(p) for v in shows.values() for p in itertools.combinations(v, 2))
    for v in g.values():
        apart = []
        for c in sorted((c for c in v if own[c]), key=lambda c: (-own[c], c)):
            if all(both[frozenset((c, d))] == 1 for d in apart): apart.append(c)
        for c in sorted(v - set(apart or [min(v)])):
            a, b = sorted((top(c), top(max(apart or [min(v)], key=lambda d: (both[frozenset((c, d))], own[d], d)))))
            if a != b: up[b] = a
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
    c, _, _, low = metals_of(facts); return stability.rings_matter(links(facts), c, low)


def links(facts) -> dict:
    """The bonds between metals and linkers, without those of metals that the framework does not need, where that was looked at (stage grip)."""
    return facts.get("framework_linkages") or facts["linkages"]


def grip_matters(facts) -> bool:
    """Could the class rest on a metal that the framework does not need: an alkali ion, or an ion or complex in the pores?"""
    c, _, _, low = metals_of(facts); e = set(facts["metals"])
    return bool({("low", "carboxylate"), ("low", "azolate")} & stability.valences(facts["linkages"], c, low)) and bool(e & grip.ALKALI and e - grip.ALKALI or {"metal_complex_kept", "counterions"} & set(facts["flags"]))


def mixed_valence(facts) -> bool:
    """Is only a part of the iron or chromium below its 3+ state? The linkers fix the sum of the charges, so this is what they come to on average."""
    c, m, q, low = metals_of(facts); return bool(low) and q["metal_charge_required"] - sum(c["full_state"][e] for e in m if e not in c["variable"]) > 2 * sum(e in c["variable"] for e in m)


MIXED = "mixed_valence"          # no rule: what is known concerns nodes of divalent metals or nodes of trivalent ones
WEAK = ("zinc_oxide_cluster_carboxylate", "low_valent_carboxylate", "azolate_and_neutral_donor", "low_valent_azolate")          # the classes with a published breakdown, the weakest first


def metal_class(facts) -> str:
    c, m, q, low = metals_of(facts)
    if stability.zinc_oxide(facts["linkages"], m, q): return "zinc_oxide_cluster_carboxylate"
    k = stability.classify(links(facts), c, low, facts.get("rings")); return MIXED if k == "low_valent_carboxylate" and mixed_valence(facts) and k != stability.classify(links(facts), c, (), facts.get("rings")) else k


def trusted(facts) -> bool:
    """Does the formula of a file balance, with nothing impossible, missing or disordered in it?"""
    return facts["charge"]["verdict"] == "balanced" and not facts.get("defects") and not {"hydrogens_missing_on_oxygen_or_nitrogen", "disorder"} & set(facts["flags"])


def common_class(files) -> str | None:
    """The class of a framework from all files that show it: [(class, can the file be trusted)]. A hydrogen in the wrong place can hide a carboxylate, so files that can be trusted decide if there
    are any, and the larger number wins. At a tie the weaker bond counts, as it does within one file."""
    n = Counter([k for k, good in files if good] or [k for k, _ in files]); return min(n, key=lambda k: (-n[k], WEAK.index(k) if k in WEAK else len(WEAK) + (k == "other"), k)) if n else None


def conditions(p) -> str:
    """What a framework was tested in, in words."""
    return "pH " + " to ".join(f"{x:g}" for x in p) if isinstance(p, list) else f"pH {p:g}" if isinstance(p, (int, float)) else str(p)


def under(e) -> dict:
    """Temperature and exposure time of a test, where what was read gives them."""
    return dict(T=e.get("T"), time=e.get("time"))


def stable(facts, case, called, paper, doi=None, kind=None) -> dict:
    """The stability call for one feed. called: names from names(refs)[core]. paper: this framework's statements from by_paper(). kind: the class of the framework from common_class()."""
    s, papers, known = tables(); w = CASES[case]; own = metal_class(facts); k = kind or own; other = f" This file alone would count as {own.replace('_', ' ')}; the class is the one that the files of this framework show together." if own != k else ""
    for n in called:          # an entry that rests on the class of the framework says no more than the class rule below
        if (e := known.get(n, {}).get(w)) and (e["call"] == "degrades" or e.get("evidence_class") != "metal_linker_class"): return dict(stability.entry(e), **under(e), material=n, metal_linker_class=k)
    p = agreed(paper or [], case) or said(doi, facts)
    if p and p[case]: return dict(call=p[case], evidence="this_framework" if p["scope"] == "same" else "same_series", pH_tested=p["pH"], doi=p["doi"], access="abstract", note=p["note"], **under(p), material="the framework of that paper", metal_linker_class=k)
    near = next(iter(paper or []), None) or said(doi, facts); none = f"No test of this framework that covers {'pH 2.2' if case == 'A' else 'pH 7'} was found" + (f"; its paper reports one {'in' if isinstance(near['pH'], str) else 'at'} {conditions(near['pH'])} ({near['doi']})" if near and near.get("pH") else "") + ". "; lead = none if near else ""
    if k == MIXED: return dict(NONE, note=lead + "Its iron or chromium is partly divalent and partly trivalent. The class rules cover nodes of one kind or the other, so none applies." + other, material=None, metal_linker_class=k)
    r = stability.by_class(k, s, w); kind = k.replace("_", " ") + "s"
    if r["call"] == "degrades": return dict(r, **under(s["classes"]["rules"][k]), material=kind, metal_linker_class=k) | dict(note=(r["note"] or "").strip() + other)
    # A class that usually survives says nothing about this member of it, so the answer stays unknown.
    return dict(NONE, note=(lead + r["note"].strip() if r["call"] == "unknown" else f"{none}Its class, {kind}, counts as {r['call']} ({r['doi']}), which is a pointer and no evidence for this one. {r['note'].strip()}") + other, material=None, metal_linker_class=k)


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
    """The stability evidence for both feeds in words, said once where it is the same. After each call: what the framework was tested in, and how much of the paper was read."""
    test = lambda p: None if p is None else f"test: {conditions(p)}"; more = lambda q: f" ({'; '.join(x)})" if (x := [x for x in (test(q.get("pH_tested")), q.get("access") and f"read: {q['access'].replace('_', ' ')}") if x]) else ""
    word = dict(degrades="published breakdown", supported="published evidence that it survives", contested="published evidence disagrees", unknown="unknown"); on = lambda q: "" if q["evidence"] == "none" else f"; {LEVEL[q['evidence']]} was tested only under other conditions{more(q)}" if q["call"] == "unknown" else f", for {LEVEL[q['evidence']]}{more(q)}"
    say = lambda k, q: f"{k}: {word[q['call']]}{on(q)}."; a, b = S["A"], S["B"]
    return f"{say('pH 2.2', a)} {say('pH 7', b)} {a['note']}" if a["note"] == b["note"] else f"{say('pH 2.2', a)} {a['note']} {say('pH 7', b)} {b['note']}"
