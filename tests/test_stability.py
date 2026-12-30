from conftest import latest
from hmfscreen import db, identity, prov, stability as st

PAPER = dict(doi="10.1/x", scope="same", note="n")
C = prov.cfg("stability"); K = C["classes"]
ZN = {"Zn": {"carboxylate": 8}}


def group(link): return st.classify(link, K)


def test_range_above_the_feed_cannot_support_it():
    pH = dict(A_as_received=2.2, B_neutralised=7.0)
    assert st.check_ranges([dict(PAPER, pH=[4, 11], A="supported", B="supported")], pH) == [("10.1/x", "A_as_received")]
    assert st.check_ranges([dict(PAPER, pH=[2, 11], A="supported", B="supported")], pH) == []


def test_no_listed_paper_supports_a_pH_it_did_not_test():
    assert st.check_ranges(C["papers"], st.scenario_pH()) == []


def test_own_evidence_outranks_the_class_rule():
    """Two zinc carboxylates with a published test of their own, found by the paper that reported them, and one without."""
    doi = db.table().DOI.astype(str).str.strip().str.lower(); own = lambda d: next(i for i in doi.index if doi[i] == d)
    call = lambda i: st.call(i, doi, group(ZN), C, "A_as_received"); a, b = call(own("10.1021/acsami.0c04538")), call(own("10.1039/d0dt00402b"))
    assert (a["call"], a["evidence"]) == ("supported", "this_framework")
    assert b["call"] == "degrades" and b["evidence"] == "metal_linker_class"          # tested to pH 4 only, which does not decide pH 2.2
    known = {x["doi"].lower() for x in C["papers"]}; listed = identity.spread({f["coreid"]: f for f in C["frameworks"]}); other = next(i for i in doi.index if i not in listed and not {doi[j] for j in identity.groups()[i]} & known)
    assert call(other)["call"] == "degrades"


def test_no_evidence_is_unknown_and_never_stable():
    for link in ({"Zn": {"pyridyl": 4}}, {"Eu": {"carboxylate": 8}}):
        r = st.by_class(group(link), C, "A_as_received"); assert (r["call"], r["doi"], r["evidence"]) == ("unknown", None, "none")


def test_every_call_that_decides_carries_a_doi():
    for r in K["rules"].values(): assert r["doi"] or {r["A_as_received"], r["B_neutralised"]} == {"unknown"}
    for r in prov.load(latest("results/stability.json"))["frameworks"].values():
        for s in st.SCENARIOS: assert r[s]["doi"] or r[s]["call"] == "unknown"


def test_the_weakest_linkage_decides():
    assert group({"Zr": {"carboxylate": 8}}) == "high_valent_carboxylate"
    assert group({"Zr": {"carboxylate": 8}, "Zn": {"carboxylate": 4}}) == "low_valent_carboxylate"
    assert group({"Al": {"carboxylate": 4}}) == "aluminium_carboxylate"


def test_the_zinc_oxide_cluster_is_a_class_of_its_own():
    """Zn4O(RCO2)6 is told by its atoms and bonds from a zinc paddlewheel, from a cluster that pyrazolates join and from zinc with loose oxygens."""
    q = dict(bare_oxygens=1); assert st.zinc_oxide({"Zn": {"carboxylate": 12, "other_O": 4}}, ["Zn"] * 4, q) and st.zinc_oxide({"Zn": {"carboxylate": 11, "other_O": 4}}, ["Zn"] * 4, q)
    assert not st.zinc_oxide({"Zn": {"carboxylate": 8, "pyridyl": 2}}, ["Zn"] * 2, dict(bare_oxygens=0)) and not st.zinc_oxide({"Zn": {"azolate": 12, "carboxylate": 12, "other_O": 4}}, ["Zn"] * 4, q)
    assert not st.zinc_oxide({"Zn": {"carboxylate": 12, "other_O": 4}}, ["Zn"] * 5, q) and not st.zinc_oxide({"Zn": {"carboxylate": 12, "other_O": 4}, "Co": {"other_O": 1}}, ["Zn"] * 4 + ["Co"], q)
    r = st.by_class("zinc_oxide_cluster_carboxylate", C, "B_neutralised"); assert (r["call"], r["evidence"], r["doi"]) == ("degrades", "metal_linker_class", "10.1021/la103234u")
    assert st.by_class(group(ZN), C, "B_neutralised")["call"] == "unknown"          # a paddlewheel is not judged by it


def ring(symbols, more=(), metal="Zn"):
    """A flat five-membered ring with a metal on its first nitrogen and other atoms where asked for: {place in the ring: element}."""
    import numpy as np
    from ase import Atoms
    from hmfscreen.framework import Framework
    at = lambda k, r: (r * np.cos(2 * np.pi * k / 5) + 10, r * np.sin(2 * np.pi * k / 5) + 10, 10.0); far = {"H": 1.0, "C": 1.45, metal: 2.0}; n = symbols.index("N"); out = {n: metal} | {k: "H" for k, e in enumerate(symbols) if e == "C"} | dict(more)
    a = Atoms([*symbols, *out.values()], positions=[*(at(k, 1.14) for k in range(5)), *(at(k, 1.14 + far[e]) for k, e in out.items())], cell=[20, 20, 20], pbc=True)
    f = object.__new__(Framework); from hmfscreen import framework; old, framework.read_p1 = framework.read_p1, lambda p: a
    try: f.__init__(None)
    finally: framework.read_p1 = old
    return st.azoles(f)


def test_neutral_nitrogen_rings_are_no_azolates():
    """An azolate carries metals only. With hydrogen or carbon on a nitrogen, or oxygen or sulfur in the ring, it is a neutral donor; with a single nitrogen it is part of a porphyrin."""
    im, pz, tz = ("N", "C", "N", "C", "C"), ("N", "N", "C", "C", "C"), ("N", "N", "N", "C", "C")
    assert ring(im, {2: "Zn"}) == {"Zn": {"azolate": 2}} and ring(im, {2: "C"}) == ring(im, {2: "H"}) == {"Zn": {"neutral": 1}} and ring(("N", "C", "O", "C", "C")) == {"Zn": {"neutral": 1}} and ring(("N", "C", "C", "C", "C")) == {"Zn": {"porphyrin": 1}}
    assert ring(pz, {1: "Ni"}, "Ni") == {"Ni": {"azolate": 2, "pyrazolate": 2}} and ring(pz, {1: "H"}, "Ni") == {"Ni": {"neutral": 1}} and ring(tz) == {"Zn": {"azolate": 1}} and ring(tz, {1: "C"}) == {"Zn": {"neutral": 1}}
    k = lambda link, rings: st.classify(link, K, rings=rings); zn, ni = {"Zn": {"azolate": 8}}, {"Ni": {"azolate": 48, "other_O": 12}}
    assert k(zn, {"Zn": {"azolate": 8}}) == "low_valent_azolate" == group(zn) and k(zn, {"Zn": {"neutral": 8}}) == "pyridyl_or_neutral_donor" and k(zn, {"Zn": {"azolate": 4, "neutral": 4}}) == "azolate_and_neutral_donor" and k(zn, {"Zn": {"porphyrin": 4}}) == "other" == k(zn, {})
    assert k(ni, {"Ni": {"azolate": 48, "pyrazolate": 48}}) == "nickel_pyrazolate" and k(ni, {"Ni": {"azolate": 48, "pyrazolate": 24}}) == "low_valent_azolate" and k(zn, {"Zn": {"azolate": 8, "pyrazolate": 8}}) == "low_valent_azolate"
    both = {"Cu": {"azolate": 8, "pyridyl": 4}}; assert k(both, {"Cu": {"azolate": 8}}) == "azolate_and_neutral_donor" and k(both, {"Cu": {"neutral": 8}}) == "pyridyl_or_neutral_donor" and k({"Zr": {"carboxylate": 8}, "Cu": {"azolate": 4}}, {"Cu": {"porphyrin": 4}}) == "other"
    call = lambda c, s: st.by_class(c, C, s)["call"]; A, B = st.SCENARIOS
    assert [call(c, A) for c in ("low_valent_azolate", "azolate_and_neutral_donor", "nickel_pyrazolate", "pyridyl_or_neutral_donor")] == ["degrades", "degrades", "unknown", "unknown"] and call("azolate_and_neutral_donor", B) == "unknown"


def test_iron_two_is_told_from_iron_three():
    """Paddlewheel Fe2(RCOO)4 needs 4 charges from two irons; an Fe3O node needs 8 from three, one less than 3+ would give, because the database strips its anion."""
    assert st.reduced(["Fe", "Fe"], dict(metal_charge_required=4, bare_oxygens=0), K)
    assert not st.reduced(["Fe"] * 3, dict(metal_charge_required=8, bare_oxygens=1), K)
    assert not st.reduced(["Zr"] * 6, dict(metal_charge_required=20, bare_oxygens=0), K)          # zirconium has no lower state here
    assert st.classify({"Fe": {"carboxylate": 8}}, K, ["Fe"]) == "low_valent_carboxylate" and group({"Fe": {"carboxylate": 8}}) == "high_valent_carboxylate"


def test_frameworks_outside_the_database_get_a_call_for_both_feeds():
    for n in C["not_in_the_database"]:
        for s in st.SCENARIOS: r = st.outside(n, s); assert r["call"] in ("supported", "contested", "unknown", "degrades") and (r["doi"] or r["call"] == "unknown")
