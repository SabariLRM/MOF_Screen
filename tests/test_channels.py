"""Controls with known answers: one isolated molecule in a 30 A box leaves every site exposed."""
import numpy as np, pytest
from ase.build import molecule
from ase.io import write
from hmfscreen import channels as ch, db, prov
from hmfscreen.framework import Framework


def pore(tmp_path, name):
    a = molecule(name); a.set_cell([30] * 3); a.center(); p = tmp_path / "m.cif"; write(p, a)
    return Framework(p)


@pytest.mark.parametrize("name", ["H2CO", "CH3OH", "C5H5N"])
def test_exposed_acceptor_is_reached(tmp_path, name):
    f = pore(tmp_path, name); gs = ch.conformers(); p = ch.Pore(f, gs[0])
    i = next(k for k in range(f.n) if f.sym[k] in "ON")
    d = ch.any_conformer(p, gs, lambda q: q.oh_h, ch.oh_direction, f.pos[i], ch.outward(f, i), np.arange(1.6, 2.7, 0.2),
                         max(np.linalg.norm(w) for _, w in f.nb[i]) + 0.1, lambda q: (q.oh_h, q.oh_o))
    assert d is not None and d <= 2.2


def test_exposed_donor_is_reached(tmp_path):
    f = pore(tmp_path, "CH3OH"); gs = ch.conformers(); p = ch.Pore(f, gs[0])
    h = next(k for k in range(f.n) if f.sym[k] == "H" and f.sym[f.nb[k][0][0]] == "O")
    v = -f.nb[h][0][1]; v = v / np.linalg.norm(v); a = gs[0].cho_o
    assert ch.any_conformer(p, gs, lambda q: a, lambda q: q.outward(a), f.pos[h], v, np.arange(1.6, 2.7, 0.2), 1.3, lambda q: (a, *q.nb[a])) <= 2.2


def test_benzene_offers_both_faces(tmp_path):
    f = pore(tmp_path, "C6H6"); g = ch.Guest()
    assert len(f.rings) == 1 and ch.pi_channel(f, ch.Pore(f, g), g)[0] == 2


def test_furan_ring_is_recognised(tmp_path):
    assert len(pore(tmp_path, "C4H4O").rings) == 1


def test_dense_packing_blocks_everything(tmp_path):
    """The same benzene in a 4.5 A box has no room for HMF: the test can say no."""
    a = molecule("C6H6"); a.set_cell([7.5, 7.5, 4.5]); a.center(); q = tmp_path / "d.cif"; write(q, a)
    f = Framework(q); g = ch.Guest()
    assert ch.pi_channel(f, ch.Pore(f, g), g)[0] == 0


def test_room_too_rare_for_a_short_search_is_found():
    """About 5 in a million random placements of HMF fit rigid UiO-66. A search of 3,000 once called that no room."""
    f = Framework(prov.ROOT / db.cif("2015[Zr][fcu]3[ASR]1")); gs = ch.conformers(); c = ch.confinement(f, ch.Pore(f, gs[0]), gs); assert 0 < c["insertion_fraction"] < 1e-4 and c["mean_buried_surface_fraction"] > 0.8 and c["fraction_below_if_none"] is None


def test_small_overlaps_only_add_contacts_and_a_full_pore_stays_full(tmp_path):
    """UiO-66 offers HMF nothing under the strict rule and several contacts if atoms may overlap by up to 0.4 A. ZIF-8 offers none either way, and a pore with no space is still refused."""
    o = ch.TH["contact_overlap_soft"]; assert (ch.TH["contact_overlap"], o) == (0.0, 0.4); gs = ch.conformers(); n = {}
    for name, i in (("UiO-66", "2015[Zr][fcu]3[ASR]1"), ("ZIF-8", "2015[Zn][sod]3[ASR]1")):
        f = Framework(prov.ROOT / db.cif(i)); a, b = (ch.contacts(f, gs, ch.Pore(f, gs[0], x)) for x in (0.0, o)); n[name] = [(c["pi_stacking"]["stackable_faces"], ch.donors(c), c["hbond_framework_acceptor"]["reached"]) for c in (a, b)]
        assert all(x <= y for x, y in zip(*n[name])) and a["hbond_framework_donor"]["donors"] == b["hbond_framework_donor"]["donors"]
    assert n["UiO-66"][0] == (0, 0, 0) and n["UiO-66"][1][1] > 0 and n["ZIF-8"] == [(0, 0, 0), (0, 0, 0)]
    a = molecule("C6H6"); a.set_cell([7.5, 7.5, 4.5]); a.center(); q = tmp_path / "d.cif"; write(q, a); f = Framework(q); assert ch.pi_channel(f, ch.Pore(f, gs[0], o), gs[0])[0] == 0
