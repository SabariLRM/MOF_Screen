import json
import numpy as np, pytest
from hmfscreen import db, ml, prov, reparse, sampling
from hmfscreen.validate import R


def test_umas_mean_is_worked_out_again_from_its_kept_energies(tmp_path, monkeypatch):
    """Ten blocks of four energies with a known mean Boltzmann factor."""
    path, T = db.cif("2015[Zn][sod]3[ASR]1"), 298.0; c = sampling.unit(sampling.host(path), T); e = -R * T / 1000 * np.log(np.repeat(np.arange(1.0, 11.0), 4)); raw = {"X": [dict(uma_kJ_mol=e.tolist(), weight=[2.0] * 40)]}
    monkeypatch.setattr(prov, "read_raw", lambda r: json.dumps(raw)); reparse.energies.cache_clear(); got = reparse.isotherm(dict(path="p", sha256="s"), dict(path=path, T_K=T), "X", 0); reparse.energies.cache_clear()
    assert ml.BLOCKS == 10 and got["henry_mol_kg_Pa"] / c == pytest.approx(11.0) and got["henry_err"] / c == pytest.approx(2 * np.std(np.arange(1.0, 11.0), ddof=1) / 10 ** 0.5)
