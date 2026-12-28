"""One small call of the real model, on the processor: a water molecule at three places beside benzene in a large box."""
import numpy as np, pytest
from ase.build import molecule
from hmfscreen import ml, prov

pytestmark = pytest.mark.skipif(not (prov.ROOT / prov.cfg("uma")["weights"]).exists(), reason="UMA's weights are not installed")


def test_the_zero_does_not_depend_on_where_the_guest_is():
    host, guest = molecule("C6H6"), molecule("H2O"); at = lambda d: np.vstack([host.positions + 15, guest.positions + 15 + np.array(d)])          # its hydrogens point at the ring
    z = ml.uma([*host.symbols, *guest.symbols], np.eye(3) * 30, [at([0, 0, 3.4]), at([0, 0, 5.0]), at([12.0, 0, 0])], device="cpu", guest=ml.is_guest(12, 3), apart_at=[0, 1, 2]); e = z["energy"] - z["apart"]
    assert np.ptp(z["apart"]) < 0.01                        # kJ/mol: the same zero wherever the guest sits
    assert abs(e[2]) < 0.01 and e[0] < -5 and e[0] < e[1]      # nothing out of reach, attraction over the ring
