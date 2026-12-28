import re
import pytest
from hmfscreen import db, guests, prov, raspa
from hmfscreen.framework import Framework


def test_mixture_input_carries_every_fugacity(tmp_path):
    f = Framework(prov.ROOT / db.cif("2015[Zn][sod]3[ASR]1")); want = dict(HMF=2e-3, formic_acid=0.5, water=3100.0); raspa.write_mixture(tmp_path, f, f.atoms.info["q"], {"HMF": (guests.model("HMF"), want["HMF"]), "formic_acid": (guests.model("formic_acid"), want["formic_acid"]), "water": (raspa.spce(), want["water"])}, 100, 298.0)
    t = (tmp_path / "simulation.input").read_text(); P = float(re.search(r"ExternalPressure (\S+)", t)[1]); x = list(map(float, re.findall(r"MolFraction (\S+)", t))); names = re.findall(r"MoleculeName (\S+)", t)
    assert sum(x) == pytest.approx(1) and {n: P * y for n, y in zip(names, x)} == pytest.approx(want, rel=1e-8) and t.count("FugacityCoefficient 1.0") == 3 and t.count("IdentityChangesList 0 1 2") == 3


def test_a_run_can_be_repeated():
    a, b = (raspa.widom("2015[Zn][sod]3[ASR]1", raspa.spce(), "water", cycles=5) for _ in range(2)); assert a["finished"] and a == b
