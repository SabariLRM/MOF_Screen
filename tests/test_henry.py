"""The second pass of the water-affinity stage: a softer hydrogen on oxygen and nitrogen, and nothing else changed."""
from hmfscreen import db, henry, prov, raspa
from hmfscreen.framework import Framework

ZIF8, UIO66 = "2015[Zn][sod]3[ASR]1", "2015[Zr][fcu]3[ASR]1"


def test_only_hydrogen_on_oxygen_and_nitrogen_is_softened():
    f = Framework(prov.ROOT / db.cif(UIO66)); before = list(f.sym); assert henry.soften(f)
    changed = [i for i, (a, b) in enumerate(zip(before, f.sym)) if a != b]; assert {before[i] for i in changed} == {"H"} and {f.sym[i] for i in changed} == {"Hb"}
    assert all({f.sym[j] for j, _ in f.nb[i]} <= {"O", "N"} for i in changed) and all("O" not in {f.sym[j] for j, _ in f.nb[i]} for i, s in enumerate(f.sym) if s == "H")
    g = Framework(prov.ROOT / db.cif(ZIF8)); assert not henry.soften(g) and "Hb" not in g.sym


def test_the_softer_type_keeps_the_radius_and_loses_the_well():
    t = raspa.framework_lj(); assert t["Hb"][1] == t["H"][1] and abs(t["Hb"][0] * raspa.KB - 0.0001) < 1e-12 and abs(t["H"][0] * raspa.KB - 0.0152) < 1e-5


def test_the_second_pass_skips_frameworks_it_cannot_change_and_lets_water_closer_in_the_others():
    assert henry.one((ZIF8, None, 1000, True)) is None
    a, b = (henry.one((UIO66, None, 100_000, soft)) for soft in (False, True)); assert b["henry_mol_kg_Pa"] > a["henry_mol_kg_Pa"]
