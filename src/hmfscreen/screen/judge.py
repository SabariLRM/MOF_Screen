"""The verdict on a structure from what the checks found. Only the named checks can reject; a missing value never does.

PASS, FAIL and REVIEW follow the checks in order and stop at the first definitive failure. COULD NOT ASSESS means a tool
or the file left a needed answer open. Checks A to F do not depend on the feed, check G is made for each feed.
"""
from __future__ import annotations
from ..framework import RVDW
from . import pores
from .settings import limit

CHECKS = dict(A="CIF validity and supported elements", B="structural validity", C="formula and charge balance", D="pore opening", E="continuous channels", F="HMF fit", G="stability in water at the feed's pH")
PASS, FAIL, REVIEW, OPEN = "PASS", "FAIL", "REVIEW", "COULD NOT ASSESS"
CASE = dict(A="pH 2.2", B="pH 7")


def early(c, label=None, lost=None) -> list:
    """Checks A to C from the cleaning result: [(check, status, reason)], ending at the first failure. lost: (what is missing from the file, why it is thought so)."""
    if "not_assessed" in c: return [("A", OPEN, f"the file could not be processed: {c['not_assessed']}")]
    if "unreadable" in c: return [("A", FAIL, c["unreadable"])]
    if odd := [e for e in c["elements"] if e not in RVDW]: return [("A", FAIL, f"no atomic radius for {', '.join(odd)}")]
    out = [("A", PASS, None)]
    if "disorder_unresolved" in c["flags"]: return [*out, ("B", OPEN, "the file superimposes alternative atom positions without saying which belong together")]
    soft = None
    if d := c["defects"]:
        why = "; ".join(f"{v['n']} {k.replace('_', ' ')} ({', '.join(v['first'][:3])})" for k, v in d.items()); own = c.get("skeleton")
        if own is None or own["defects"]: return [*out, ("B", FAIL, why)]
        soft = None if own.get("usual") else f"{why}. {own['note']}, so this is a doubt about the file and not a definite failure"
    if not c["rank"] and "held_by_long_bonds" not in c["flags"]: return [*out, ("B", FAIL, "no chain of bonds runs through the crystal: the file holds separate molecules, not a framework")]
    out.append(("B", REVIEW, soft) if soft else ("B", PASS, None)); q = c["charge"]
    if not c["metals"] or "C" not in c["elements"]: return [*out, ("C", FAIL, "no metal: not a metal-organic framework" if not c["metals"] else "no carbon: not a metal-organic framework")]
    if q["verdict"] == "unbalanced":
        need, (lo, hi) = q["metal_charge_required"], q["reachable"]; why = f"the formula does not balance: the other atoms need {need:+d} from the metals, which can give {lo:+d}" + (f" to {hi:+d}" if hi != lo else "") + ". Counterions or hydrogens are missing or surplus"
        doubt = "; its collection calls it neutral, so the two disagree" if label == "neutral" else "; but hydrogens or ions are drawn wrongly in this file, so its formula is not reliable" if soft else None
        return [*out, ("C", REVIEW, why + doubt) if doubt else ("C", FAIL, why)]
    return [*out, ("C", REVIEW, lost[1]) if lost else ("C", PASS, None)]


def apart(c, hold) -> tuple:
    """Check B once more for a structure that HMF fits into: do its chains, layers or cages touch? hold: the result of hold.parts()."""
    if "not_assessed" in hold: return "B", OPEN, f"whether its separate parts touch could not be worked out: {hold['not_assessed']}"
    if hold["touch"] and hold["gap_A"] <= limit("parts_touch")["value_A"]: return "B", PASS, None
    return "B", REVIEW, f"its {('separate molecules', 'chains', 'layers')[c['rank']]} do not touch: in at least one direction the file leaves a gap {'%.1f A wider than' % hold['gap_A'] if hold['touch'] else 'more than 9 A beyond'} van der Waals contact. Nothing in the file holds them there, so the space between them is not shown to be a pore. Solvent, ions or a part of the crystal that kept them apart is missing"


ONLY_SMALLER = "though it was shown only for guests smaller than HMF"


def pore(z, fit, flex, opens=None) -> list:
    """Checks D to F. flex: published evidence that the framework opens for a molecule as large as HMF; it turns a failure of the rigid crystal into a pass.
    opens: such evidence for smaller guests only; it turns a failure into a review."""
    ok = lambda why: (PASS, f"flexibility_override: {why} in the rigid crystal, which alone is not decisive; {flex['doi']}: {' '.join(flex['evidence'].split())}")
    may = lambda why: (REVIEW, f"{why} in the rigid crystal, which alone is not decisive. The framework is published as one that opens, {ONLY_SMALLER}. {opens['doi']}: {' '.join(opens['evidence'].split())}")
    if z is None: return [("D", OPEN, "no pore size yet")]
    if "not_assessed" in z: return [("D", OPEN, f"Zeo++: {z['not_assessed']}")]
    w, p = pores.width(), z["limiting_A"]; gap = f"opening {p:.2f} A, {'%.2f A narrower than' % (w - p) if p < w else '%.2f A wider than' % (p - w)} HMF ({w:.2f} A)"; kind = pores.network(z)
    if z["accuracy"] != "full": gap += "; from Zeo++'s quick setting, which reads up to 0.5 A too wide, and decided with that margin"
    elif min(abs(p - w), abs(p - w + limit("pore_review_margin")["value_A"])) < limit("zeo_shortcuts")["scatter_A"]: gap += "; closer to the limit than Zeo++'s own scatter of 0.03 A"
    v = z["verdict"]; out = []
    if v == "pass": out += [("D", PASS, gap), ("E", PASS, "along " + ", ".join(pores.directions(z)) if pores.directions(z) else kind)]
    elif flex: out += [("D", *ok(gap)), ("E", *ok(kind))]
    elif opens: out += [("D", *may(gap)), ("E", *may(kind))]
    elif v == "fail": return [("D", FAIL, gap)]
    else: out += [("D", REVIEW, f"{gap}. Within the {limit('pore_review_margin')['value_A']:g} A margin, which is a judgement call"), ("E", REVIEW, f"{kind}; HMF could pass only if the framework gives way")]
    if fit is None: return [*out, ("F", OPEN, "no placement search yet")]
    if "not_assessed" in fit: return [*out, ("F", OPEN, f"placement search: {fit['not_assessed']}")]
    if fit["fits"]: return [*out, ("F", PASS, f"placed after {fit['attempts']:,} attempts")]
    miss = f"no placement of HMF in {fit['attempts']:,} attempts"
    return [*out, ("F", *ok(miss)) if flex else ("F", *may(miss)) if opens else ("F", FAIL, miss + ": a failure to find one within the search budget, not a proof that none exists")]


def stability(s) -> tuple:
    """Check G for one feed."""
    from .evidence import LEVEL
    said = f"{s['note']} Evidence: {LEVEL[s['evidence']]}" + (f", {s['doi']}" if s["doi"] else "")
    return ("G", FAIL, "published breakdown in water at this pH. " + said) if s["call"] == "degrades" else ("G", PASS, "stability = unknown" if s["call"] == "unknown" else f"stability {s['call']}. {said}")


def status(steps) -> tuple:
    """(status, check, reason) of a list of checks: the first failure, else the first open answer, else the first doubt."""
    for s in (FAIL, OPEN, REVIEW):
        if hit := next((x for x in steps if x[1] == s), None): return s, hit[0], hit[2]
    return PASS, None, None


def verdict(c, z=None, fit=None, stab=None, flex=None, label=None, opens=None, lost=None, hold=None) -> dict:
    """Everything about one structure. stab: {case: stability call}. hold: whether its parts touch, for chains, layers and cages."""
    steps = early(c, label, lost)
    if status(steps)[0] not in (FAIL, OPEN): steps += pore(z, fit, flex, opens)
    away = apart(c, hold) if hold and status(steps)[0] not in (FAIL, OPEN) else None
    if away and away[1] != PASS: steps = [away if s[0] == "B" else s for s in steps]
    done = status(steps); cases = {}
    for k in CASE:
        mine = [*steps, stability(stab[k])] if done[0] not in (FAIL, OPEN) and stab else steps; cases[k] = dict(zip(("status", "check", "reason"), status(mine)), steps=mine)
    a, b = cases["A"], cases["B"]; best = min((a, b), key=lambda x: (PASS, REVIEW, OPEN, FAIL).index(x["status"])); differ = a["status"] != b["status"]
    note = "; ".join(f"{CASE[k]}: {x['status']}" + (f" ({CHECKS[x['check']]})" if x["check"] else "") for k, x in cases.items()) if differ else None
    return dict(status=best["status"], check=best["check"], reason=best["reason"], differs=note, cases=cases, flexibility_override=bool(flex) and any("flexibility_override" in str(s[2]) for s in steps), opens_for_smaller_guests=bool(opens) and any(ONLY_SMALLER in str(s[2]) for s in steps), missing=lost[0] if lost and any(s[:2] == ("C", REVIEW) for s in steps) else None, apart=bool(away) and away[1] == REVIEW)
