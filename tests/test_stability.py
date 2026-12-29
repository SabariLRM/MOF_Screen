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
    for r in prov.load("results/stability.json")["frameworks"].values():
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


def test_iron_two_is_told_from_iron_three():
    """Paddlewheel Fe2(RCOO)4 needs 4 charges from two irons; an Fe3O node needs 8 from three, one less than 3+ would give, because the database strips its anion."""
    assert st.reduced(["Fe", "Fe"], dict(metal_charge_required=4, bare_oxygens=0), K)
    assert not st.reduced(["Fe"] * 3, dict(metal_charge_required=8, bare_oxygens=1), K)
    assert not st.reduced(["Zr"] * 6, dict(metal_charge_required=20, bare_oxygens=0), K)          # zirconium has no lower state here
    assert st.classify({"Fe": {"carboxylate": 8}}, K, ["Fe"]) == "low_valent_carboxylate" and group({"Fe": {"carboxylate": 8}}) == "high_valent_carboxylate"


def test_frameworks_outside_the_database_get_a_call_for_both_feeds():
    for n in C["not_in_the_database"]:
        for s in st.SCENARIOS: r = st.outside(n, s); assert r["call"] in ("supported", "contested", "unknown", "degrades") and (r["doi"] or r["call"] == "unknown")
