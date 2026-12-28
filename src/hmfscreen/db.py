"""CoRE MOF 2024 (public SI release 2025-02-04): table and CIF access."""
from __future__ import annotations
import functools
import pandas as pd
from . import prov

BASE = "data/coremof2024"
SETS = {"ASR": "ASR", "ION": "Ion"}     # all-solvent-removed and ion-containing, computation-ready


@functools.lru_cache
def table() -> pd.DataFrame:
    d = pd.concat([pd.read_csv(prov.ROOT / BASE / f"{k}_data_SI_20250204.csv", encoding="utf-8-sig").assign(set=k)
                   for k in SETS], ignore_index=True)
    return d.rename(columns={"PLD (Å)": "pld", "LCD (Å)": "lcd", "PV (cm3/g)": "pv", "ASA (m2/g)": "asa",
                             "Density (g/cm3)": "density", "Metal Types": "metals",
                             "topology(AllNodes)": "topology", "structure_dimension": "dim"}).set_index("coreid")


def cif(coreid: str) -> str:
    """Project-relative CIF path."""
    return f"{BASE}/SI/CR/{SETS[table().loc[coreid, 'set']]}/{coreid}.cif"


def cif_text(a, q=None, name="x") -> str:
    """A P1 CIF of an ASE structure. The atom columns start label, type, x, y, z because pyeqeq
    assumes that order and returns scrambled charges for any other, without an error."""
    c = a.cell.cellpar(); k = ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")
    head = [f"data_{name}"] + [f"_cell_{n} {v:.6f}" for n, v in zip(k, c)] + ["_symmetry_space_group_name_H-M 'P 1'", "_symmetry_Int_Tables_number 1", "loop_", "_symmetry_equiv_pos_as_xyz", " 'x,y,z'", "loop_"]
    cols = ["label", "type_symbol", "fract_x", "fract_y", "fract_z"] + (["charge"] if q is not None else [])
    rows = [f"{s}{i + 1} {s} {x:.8f} {y:.8f} {z:.8f}" + (f" {q[i]:.8f}" if q is not None else "") for i, (s, (x, y, z)) in enumerate(zip(a.get_chemical_symbols(), a.get_scaled_positions()))]
    return "\n".join(head + ["_atom_site_" + n for n in cols] + rows) + "\n"
