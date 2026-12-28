"""Charge balance on frameworks whose formulas are known."""
import pytest
from hmfscreen import db, prov
from hmfscreen.framework import Framework

KNOWN = {"2015[Zn][sod]3[ASR]1": 12, "2015[Zr][fcu]3[ASR]1": 24, "2020[Cu][tbo]3[ASR]1": 24, "2023[Al][nan]3[ASR]1": 24}


@pytest.mark.parametrize("cid,q", KNOWN.items())
def test_known_frameworks_balance(cid, q):
    r = Framework(prov.ROOT / db.cif(cid)).charge_balance()
    assert (r["verdict"], r["metal_charge_required"]) == ("balanced", q)


def test_removing_a_linker_unbalances(tmp_path):
    """The check can fail: delete one carboxylate carbon-oxygen group and it must notice."""
    f = Framework(prov.ROOT / db.cif("2015[Zn][sod]3[ASR]1")); a = f.atoms
    ring = f.fragments[0]; del a[[i for i in ring]]; p = tmp_path / "x.cif"; a.write(p)
    assert Framework(p).charge_balance()["verdict"] == "unbalanced"
