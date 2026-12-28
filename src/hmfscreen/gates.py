"""All validity gates in order. The first one a framework fails is the reason it is excluded."""
from __future__ import annotations
from . import identity, prov

ORDER = ("s1_sanity", "s2_geometry", "s1b_mofchecker", "s3_stability")
FILES = ("results/sanity.json", "results/geometry.json", "results/mofchecker.json", "results/stability.json")


def verdicts(scenario: str) -> dict:
    """coreid -> dict(failed=gate or None, reason, kind). kind says what the reason rests on."""
    san, geo, chk, stab = (prov.load(f)["frameworks"] for f in FILES); out = {}
    for i in san:
        g = geo[i]; s = stab.get(i, {}).get(scenario)
        if san[i]["verdict"] != "pass": f = ("s1_sanity", "; ".join(san[i]["reasons"]), "structure")
        elif g["verdict"] == "closed_form": f = ("s2_geometry", f"closed form (pore-limiting diameter {g['pld']:.2f} A) of a framework carried by its open copy {g['open_copy']}", "published crystal structures")
        elif g["verdict"] == "rejected": f = ("s2_geometry", f"pore-limiting diameter {g['pld']:.2f} A is below HMF's narrowest width, and no published evidence was found that a molecule of its size gets in" + (f"; the exclusion may be wrong, {g['doubt']['text']}" if "doubt" in g else ""), "rigid-pore geometry")
        elif chk[i]["verdict"] != "pass": f = ("s1b_mofchecker", ", ".join(chk[i]["reasons"]), "structure")
        elif s["call"] == "degrades": f = ("s3_stability", s["note"], s["evidence"])
        else: f = (None, None, None)
        out[i] = dict(failed=f[0], reason=f[1], kind=f[2], doi=s["doi"] if f[0] == "s3_stability" else g.get("doubt", {}).get("doi") if f[0] == "s2_geometry" else None)
    return out


def survivors(scenario: str) -> list:
    return [i for i, v in verdicts(scenario).items() if v["failed"] is None]


def attrition(scenario: str) -> list:
    """Entries and distinct frameworks left after each gate. A framework is left while any copy of it is."""
    v = verdicts(scenario); alive = set(v); G = identity.groups(); n = lambda s: len({tuple(G[i]) for i in s}); rows = [dict(gate="database", entered=len(v), removed=0, left=len(v), frameworks_left=n(alive))]
    for g in ORDER:
        gone = {i for i in alive if v[i]["failed"] == g}; rows.append(dict(gate=g, entered=len(alive), removed=len(gone), left=len(alive) - len(gone), frameworks_left=n(alive - gone))); alive -= gone
    return rows
