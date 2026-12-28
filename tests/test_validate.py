import math, pytest
from hmfscreen import raspa, validate as v


def test_slope_units():
    """An ideal gas filling 1 L of void per kg has K_H = V/(RT), so its slope must be exactly 1 L/kg."""
    T = 298.0; assert abs(v.aqueous_slope(1e-3 / (v.R * T), T) - 1) < 1e-12


def test_desolvation_counted_exactly_once():
    """One conformer at dG = -5 kcal/mol: dropping the term must raise the slope by exp(5/RT), once."""
    T = 298.0; a, b = (v.combine([1e-5], [0.0], [-5.0], T, d) for d in (True, False))
    assert b / a == pytest.approx(math.exp(5 * v.KCAL / (v.R * T)), rel=1e-12)


def test_unpopulated_conformer_does_not_matter():
    T = 298.0; one = v.combine([1e-5], [0.0], [-5.0], T); two = v.combine([1e-5, 1.0], [0.0, 1.0], [-5.0, -5.0], T)
    assert two == pytest.approx(one, rel=1e-9)


def test_parser_reads_raspa_format():
    txt = ("\t[hmf] Average Henry coefficient:  1820.21 +/- 4532.68 [mol/kg/Pa]\n"
           "\t[hmf] Average  <U_gh>_1-<U_h>_0:    -7801.0748812773 +/-    1324.3883929098 [K]       (    -64.86 +/-      11.01 kJ/mol)\nSimulation finished,  0 warnings\n")
    r = raspa.parse(txt); assert (r["henry_mol_kg_Pa"], r["henry_err"], round(r["u_ads_K"]), r["finished"]) == (1820.21, 4532.68, -7801, True)
    assert raspa.parse("aborted") == dict(henry_mol_kg_Pa=None, henry_err=None, u_ads_K=None, u_ads_err_K=None, finished=False)
