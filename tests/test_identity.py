import pytest
from hmfscreen import db, identity, prov
from hmfscreen.framework import Framework

ID = {"ZIF-8": "2015[Zn][sod]3[ASR]1", "ZIF-8 copy": "2011[Zn][sod]3[ASR]3", "UiO-66": "2015[Zr][fcu]3[ASR]1", "UiO-67": "2015[Zr][fcu]3[ASR]2"}


@pytest.fixture(scope="module")
def sig(): return {k: identity.signature(Framework(prov.ROOT / db.cif(i))) for k, i in ID.items()}


def test_copies_match_and_different_linkers_do_not(sig):
    assert sig["ZIF-8"] == sig["ZIF-8 copy"] and sig["UiO-66"] != sig["UiO-67"]


def test_the_choice_of_cell_does_not_matter(sig, tmp_path):
    a = Framework(prov.ROOT / db.cif(ID["UiO-66"])).atoms.repeat((2, 1, 1)); p = tmp_path / "big.cif"; p.write_text(db.cif_text(a)); assert identity.signature(Framework(p)) == sig["UiO-66"]


def test_evidence_reaches_every_copy_and_own_evidence_wins():
    a, b = ID["ZIF-8"], ID["ZIF-8 copy"]; assert identity.spread({a: "x"})[b] == "x" and identity.spread({a: "x", b: "y"})[a] == "x" and identity.spread({a: "x", b: "y"})[b] == "y"
