import numpy as np, pytest
from hmfscreen import ml, prov


def test_a_different_weights_file_is_refused(tmp_path, monkeypatch):
    (tmp_path / "w.pt").write_text("other"); monkeypatch.setattr(prov, "ROOT", tmp_path); monkeypatch.setattr(prov, "cfg", lambda n: dict(weights="w.pt", sha256="0" * 64)); ml.weights.cache_clear()
    with pytest.raises(prov.StaleRecord): ml.weights()
    ml.weights.cache_clear()


def test_counterpoise_needs_four_runs_per_guest_and_one_empty_host():
    G = {f"H {g}": dict(symbols=["Zn", "O", "H"], xyz=np.eye(3).tolist(), n_host=1, cell=[9, 9, 9, 90, 90, 90]) for g in ("a", "b")}; J = ml.cp2k_jobs(G)
    assert set(J) == {"H_host", *(f"H_{g}_{k}" for g in "ab" for k in ("complex", "host_full_basis", "guest_full_basis", "guest"))}
    n = lambda t: sum(l.split()[0].endswith("_ghost") for l in t.split("&COORD")[1].split("&END COORD")[0].strip().splitlines()); assert (n(J["H_a_complex"]), n(J["H_a_host_full_basis"]), n(J["H_a_guest_full_basis"]), n(J["H_a_guest"])) == (0, 2, 1, 0)


def test_equal_weights_count_in_full(): assert ml.kish(np.ones(40)) == pytest.approx(40) and ml.kish(np.r_[1.0, np.zeros(39)]) == pytest.approx(1)
