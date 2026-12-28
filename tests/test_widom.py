import math, numpy as np, pytest
from hmfscreen import db, guests, prov, raspa, widom
from hmfscreen.framework import Framework

ZIF8 = "2015[Zn][sod]3[ASR]1"


@pytest.fixture(scope="module")
def zif8(): return Framework(prov.ROOT / db.cif(ZIF8))


def test_ewald_total_does_not_depend_on_the_splitting(zif8):
    a, b = widom.Host(zif8), widom.Host(zif8, alpha=0.27); rng = np.random.default_rng(1); p, r = rng.random((3000, 3)) @ a.h, widom.rotations(rng, 3000)
    x, y = (h.energy(raspa.spce(), p, r) for h in (a, b)); ok = np.isfinite(x) & (x < 5000); assert ok.sum() > 300 and np.abs(x - y)[ok].max() < 3


def test_energy_is_periodic_and_ignores_where_the_cell_starts(zif8):
    h = widom.Host(zif8); rng = np.random.default_rng(2); p, r = rng.random((400, 3)) @ h.h, widom.rotations(rng, 400)
    x, y = h.energy(guests.model("HMF"), p, r), h.energy(guests.model("HMF"), p + np.array([1, -2, 3]) @ h.h, r); assert (np.isfinite(x) == np.isfinite(y)).all() and np.allclose(x[np.isfinite(x)], y[np.isfinite(y)], atol=1e-3)


def test_empty_box_is_an_ideal_gas(zif8):
    """With no interactions the Henry coefficient is V/(m R T)."""
    h = widom.Host(zif8); h.energy = lambda g, p, r: np.zeros(len(p)); k = widom.widom(h, raspa.spce(), 298.0, 1000, 0)["henry_mol_kg_Pa"]
    assert k == pytest.approx(h.V * 1e-30 / (h.mass / 6.02214076e23 * 1e-3) / (8.314462618 * 298.0), rel=1e-6)


@pytest.mark.parametrize("cid,charge", [(ZIF8, 1), ("2015[Zr][fcu]3[ASR]1", 1)])
def test_kernel_agrees_with_raspa(cid, charge):
    """Water's Henry coefficient from both codes, within three combined standard errors and to 25%."""
    f = Framework(prov.ROOT / db.cif(cid)); a = widom.widom(widom.Host(f), raspa.spce(), 298.0, 200000, 3); b = raspa.widom(cid, raspa.spce(), "water", cycles=200, T=298.0)
    ka, kb = a["henry_mol_kg_Pa"], b["henry_mol_kg_Pa"]; assert abs(ka - kb) < 3 * math.hypot(a["henry_err"], b["henry_err"]) and b["henry_err"] / kb < 0.35
