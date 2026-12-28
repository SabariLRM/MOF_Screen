from collections import Counter
import numpy as np, pytest
from hmfscreen import db, zifs
from hmfscreen.framework import Framework


@pytest.mark.parametrize("regular", [False, True])
def test_ordered_zif90_is_complete(regular):
    """Zn(C4H3N2O)2, twelve formula units, one oxygen per aldehyde."""
    a = zifs.ordered(0, regular); assert Counter(a.get_chemical_symbols()) == dict(Zn=12, C=96, H=72, N=48, O=24) and np.array_equal(zifs.ordered(0, regular).positions, a.positions) and not np.array_equal(zifs.ordered(1, regular).positions, a.positions)


def test_the_regular_ring_is_a_real_imidazolate_and_stays_bound(tmp_path):
    """The published ring is so distorted that carbons across it look bonded. ZIF-8's ring in its place must give 24 neutral-balancing linkers, each still on two zincs."""
    a = zifs.ordered(0, True); p = tmp_path / "z.cif"; p.write_text(db.cif_text(a)); f = Framework(p); d = a.get_all_distances(mic=True); s = np.array(a.get_chemical_symbols()); zn = np.sort(d[np.ix_(s == "Zn", s == "N")], 1)
    assert f.charge_balance()["verdict"] == "balanced" and len(f.rings) == 24 and 1.85 < zn[:, :4].min() and zn[:, :4].max() < 2.15 and zn[:, 4].min() > 2.8
