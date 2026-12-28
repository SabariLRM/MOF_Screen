"""What has been published about a framework: does it survive the feed, does it open for a molecule of HMF's size, and has HMF uptake been measured?

Evidence belongs to a framework, not to a file. Each framework with evidence has a reference CIF; every structure with the
same bond graph and number of nets, whatever collection it came from, gets the same evidence. Without evidence of its own a
framework fails only if its metal-linker class is reported to break down at that pH; everything else is unknown.
"""
from __future__ import annotations
import functools
from .. import db, framework, identity, prov, stability
from . import clean
from .settings import CASES, cfg, key

NONE = dict(call="unknown", evidence="none", pH_tested=None, doi=None, access=None, note="No published evidence was found for this framework or its metal-linker class.")
LEVEL = dict(this_framework="the exact MOF", same_series="the same framework family", metal_linker_class="a related metal-linker class", none="none")


def core(facts) -> tuple | None:
    """What identifies a framework: its bond graph without unbound species and terminal ligands, and the number of interpenetrating nets."""
    return (facts["core"], facts["nets"]) if facts.get("core") else None


def place() -> dict:
    """Name of every framework with evidence -> project path of its reference CIF."""
    out = {f["name"]: db.cif(f["coreid"]) for f in prov.cfg("stability")["frameworks"]}
    out.update({b["name"]: db.cif(b["coreid"]) for b in prov.cfg("benchmark")["frameworks"] if b.get("coreid")}); out.update({f["name"]: db.cif(f["coreid"]) for f in prov.cfg("flexible")["frameworks"]}); out.update(cfg().get("references") or {}); return out


def references(st) -> dict:
    """Name -> core, read once from the reference CIFs and kept in the store."""
    k = key(clean, framework, identity); out = {}
    for name, path in place().items():
        p = prov.ROOT / path; i = f"{path}@{prov.sha256(p)[:16]}"; r = st.get("reference", i) if st.keys("reference").get(i) == k else None
        if r is None: r = clean.process(p.read_bytes()); r.pop("cif"); r.pop("calc"); st.put("reference", [(i, k, r)])
        out[name] = core(r)
    return out


@functools.lru_cache
def tables() -> tuple:
    s = prov.cfg("stability"); return s, {x["doi"].lower(): x for x in s["papers"]}, {f["name"]: f for f in s["frameworks"]} | s["not_in_the_database"]


def names(refs) -> dict:
    """core -> names of the frameworks with evidence that have it."""
    out = {}
    for n, c in refs.items(): out.setdefault(c, []).append(n)
    return out


def flexible(refs) -> dict:
    """core -> published evidence that a molecule as large as HMF gets into the pores although the rigid crystal is too narrow."""
    return {refs[f["name"]]: f for f in [*prov.cfg("flexible")["frameworks"], *(cfg().get("flexible") or [])] if f["name"] in refs}


def by_paper(files, facts) -> dict:
    """core -> evidence from the paper that reports the structure, where that paper tests its stability. files: rows with a DOI; facts: file hash -> cleaning result."""
    out = {}
    for r in files:
        if (p := tables()[1].get((r["doi"] or "").lower())) and p["scope"] == "same" and (f := facts.get(r["sha"])) and (c := core(f)): out.setdefault(c, p)
    return out


def metal_class(facts) -> str:
    c = tables()[0]["classes"]; q = {k: 0 for k in ("metal_charge_required", "bare_oxygens")} | facts["charge"]; m = [e for e, n in facts["metals"].items() for _ in range(n)]
    return stability.classify(facts["linkages"], c, c["variable"] if "metal_charge_required" in facts["charge"] and stability.reduced(m, q, c) else ())


def stable(facts, case, called, paper, doi=None) -> dict:
    """The stability call for one feed. called: names from names(refs)[core]. paper: this framework's entry from by_paper()."""
    s, papers, known = tables(); w = CASES[case]; k = metal_class(facts)
    for n in called:
        if n in known and w in known[n]: return dict(stability.entry(known[n][w]), material=n, metal_linker_class=k)
    p = paper or papers.get((doi or "").lower())
    if p and p[case]: return dict(call=p[case], evidence="this_framework" if p["scope"] == "same" else "same_series", pH_tested=p["pH"], doi=p["doi"], access="abstract", note=p["note"], material="the framework of that paper", metal_linker_class=k)
    r = stability.by_class(k, s, w); kind = k.replace("_", " ") + "s"
    if r["call"] == "degrades": return dict(r, material=kind, metal_linker_class=k)
    # A class that usually survives says nothing about this member of it, so the answer stays unknown.
    return dict(NONE, note=r["note"] if r["call"] == "unknown" else f"No test of this framework was found. Its class, {kind}, counts as {r['call']} ({r['doi']}), which is a pointer and no evidence for this one. {r['note']}", material=None, metal_linker_class=k)


def told(S) -> str:
    """The stability evidence for both feeds in words, said once where it is the same."""
    word = dict(degrades="published breakdown", supported="published evidence that it survives", contested="published evidence disagrees", unknown="unknown"); say = lambda k, q: f"{k}: {word[q['call']]}" + (f", for {LEVEL[q['evidence']]}" if q["evidence"] != "none" else "") + "."; a, b = S["A"], S["B"]
    return f"{say('pH 2.2', a)} {say('pH 7', b)} {a['note']}" if a["note"] == b["note"] else f"{say('pH 2.2', a)} {a['note']} {say('pH 7', b)} {b['note']}"
