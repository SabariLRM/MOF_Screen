"""The fixture holds lines of a real CP2K 2026.1 run of one water molecule."""
import re
from pathlib import Path
import numpy as np, pytest
from hmfscreen import dft

WATER = (Path(__file__).parent / "data/cp2k_water.txt").read_text()


def test_a_finished_single_point_is_read():
    r = dft.parse(WATER); assert (r["energy_Eh"], r["gap_eV"], r["dispersion_Eh"]) == (-17.219847232435402, 10.719485, -0.00036390441154) and r["converged"] and (r["ranks"], r["threads"], r["version"]) == (1, 2, "2026.1")


@pytest.mark.parametrize("bad", [WATER.replace("SCF run converged in", "SCF run NOT converged in"), re.sub(r".*PROGRAM ENDED.*\n?", "", WATER), WATER.replace("ENERGY\n", "GEO_OPT\n", 1)], ids=["scf failed", "cut off", "geometry not finished"])
def test_an_unfinished_run_gives_no_energy(bad):
    assert bad != WATER; r = dft.parse(bad); assert r["energy_Eh"] is None and not r["converged"]


def test_the_abort_sentence_is_kept():
    r = dft.parse(WATER + "\n *******\n * [ABORT]      *\n *  \\___/    SCF run NOT converged.   *\n *   |       To continue, set IGNORE   *\n *******\n"); assert r["energy_Eh"] is None and "SCF run NOT converged" in r["reason"]


def test_ghost_atoms_keep_their_basis_and_lose_everything_else():
    t = dft.cp2k("x", ["O", "H", "H"], np.eye(3), [9, 9, 9, 90, 90, 90], "ENERGY", ghost=[False, True, False]); k = dict(re.findall(r"&KIND (\S+)\n(.*?)&END KIND", t, re.S))
    assert set(k) == {"O", "H", "H_ghost"} and "GHOST" in k["H_ghost"] and "POTENTIAL" not in k["H_ghost"] and "BASIS_SET DZVP-MOLOPT-SR-GTH-q1" in k["H_ghost"] and "POTENTIAL GTH-PBE-q1" in k["H"] and len(re.findall(r"^      H_ghost ", t, re.M)) == 1


def test_basis_and_potential_have_the_same_valence_charge():
    for e, (b, p) in dft.kinds(["H", "C", "N", "O", "Zn", "Zr", "Al"]).items(): assert b.rsplit("q")[-1] == p.rsplit("q")[-1], e
    with pytest.raises(ValueError): dft.kinds(["Xx"])


def test_the_input_avoids_the_known_traps():
    t = dft.cp2k("x", ["H"], [[0, 0, 0]], [9, 9, 9, 90, 90, 90]); assert all(s in t for s in ("ALPHA_BETA_GAMMA", "&GRID_INFORMATION", "DFTD3(BJ)", "REFERENCE_FUNCTIONAL PBE", "&DIAGONALIZATION", "BROYDEN_MIXING", "&GEO_OPT")) and "&OT" not in t and "&GEO_OPT" not in dft.cp2k("x", ["H"], [[0, 0, 0]], [9, 9, 9, 90, 90, 90], "ENERGY")
    assert "rm -f" in dft.command("d") and "OMP_NUM_THREADS=" in dft.command("d")
