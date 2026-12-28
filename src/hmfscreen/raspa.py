"""RASPA2 driver: Widom insertion of a rigid guest in a rigid, dry framework, and inputs for mixtures.

Widom insertion gives the affinity of an isolated molecule for an empty pore. It is
not an aqueous affinity and is never reported as one.
"""
from __future__ import annotations
import os, re, subprocess, tempfile
from pathlib import Path
import numpy as np
from ase.data import atomic_masses, atomic_numbers
from . import db, prov
from .framework import Framework

HOME = prov.ROOT / "opt/raspa2"
CUTOFF = prov.cfg("thresholds")["raspa_cutoff"]["value_A"]
KB = 0.0019872041                  # kcal/mol/K, CODATA R


def framework_lj() -> dict:
    """DREIDING non-metals and UFF metals, as shipped and cited in RASPA's own table. Hb is DREIDING's own type for hydrogen on
    oxygen and nitrogen, which that table leaves out: the same radius, and a well 0.0001 kcal/mol deep (10.1021/j100389a010, as
    listed in moltemplate's dreiding.lt). No structure file uses the name; henry.py gives it to such atoms for its second pass."""
    out = {}
    for l in (HOME / "share/raspa/forcefield/ExampleMOFsForceField/force_field_mixing_rules.def").read_text().splitlines():
        m = re.match(r"([A-Z][a-z]?)_\s+lennard-jones\s+([\d.]+)\s+([\d.]+)", l, re.I)
        if m: out[m[1]] = (float(m[2]), float(m[3]))
    return dict(out, Hb=(0.0001 / KB, out["H"][1]))


def gaff_lj() -> dict:
    """GAFF types to (epsilon/kB in K, sigma in A) from gaff.dat's Rmin/2 and kcal/mol."""
    t = (prov.ROOT / "data/forcefield/gaff.dat").read_text(); t = t[t.index("MOD4"):]
    out = {}
    for l in t.splitlines()[1:]:
        p = l.split()
        if len(p) < 3 or p[0] == "END": break
        out[p[0]] = (float(p[2]) / KB, float(p[1]) * 2 / 2 ** (1 / 6))
    return out


def spce() -> dict:
    x = (prov.ROOT / "data/forcefield/spce.xml").read_text()
    at = {m[0]: m[1:] for m in re.findall(r'<Atom type="([^"]+)" charge="([^"]+)" sigma="([^"]+)" epsilon="([^"]+)"', x)}
    o = next(v for k, v in at.items() if "O" in k); h = next(v for k, v in at.items() if "H" in k)
    r = float(re.search(r'<Bond [^>]*length="([\d.]+)"', x)[1]) * 10; a = float(re.search(r'<Angle [^>]*angle="([\d.]+)"', x)[1])
    f = lambda v: (float(v[2]) / 0.0083144626, float(v[1]) * 10)
    return dict(symbols=["O", "H", "H"], charges=[float(o[0]), float(h[0]), float(h[0])], lj=[f(o), (0.0, 1.0), (0.0, 1.0)],
                xyz=[[0, 0, 0], [r, 0, 0], [r * np.cos(a), r * np.sin(a), 0]], bonds=[[0, 1], [0, 2]], critical=(647.096, 22064000.0, 0.3443))


def write_system(d: Path, f: Framework, q, guests: dict):
    """The framework with its charges, one definition per guest and the force field. guests: {name: model}."""
    lj = framework_lj(); els = sorted(set(f.sym)); c = f.atoms.cell.cellpar()
    cif = ["data_fw"] + [f"_cell_{k} {v:.6f}" for k, v in zip(("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma"), c)]
    cif += ["_symmetry_space_group_name_Hall 'P 1'", "_symmetry_space_group_name_H-M 'P 1'", "_symmetry_Int_Tables_number 1", "loop_", "_symmetry_equiv_pos_as_xyz", " 'x,y,z'",
            "loop_"] + ["_atom_site_" + k for k in ("label", "type_symbol", "fract_x", "fract_y", "fract_z", "charge")]
    q = np.asarray(q, float) - np.mean(q)              # remove the rounding residue so the cell is neutral
    cif += [f"{s}_ {s} {x:.6f} {y:.6f} {z:.6f} {qi:.7f}" for s, (x, y, z), qi in zip(f.sym, f.atoms.get_scaled_positions(), q)]
    (d / "fw.cif").write_text("\n".join(cif) + "\n")
    rows = [f"{s}_ yes {s} {s} 0 {atomic_masses[atomic_numbers[s]]:.4f} 0 0 1.0 1.0 0 0 relative 0" for s in els]; mix = [f"{s}_ lennard-jones {lj[s][0]:.5f} {lj[s][1]:.5f}" for s in els]
    for k, (name, guest) in enumerate(guests.items()):
        g = [f"{'GMNPQR'[k]}{i}" for i in range(len(guest["symbols"]))]          # atom names no two guests share
        rows += [f"{n} yes {s} {s} 0 {atomic_masses[atomic_numbers[s]]:.4f} {ch:.6f} 0 1.0 1.0 0 0 relative 0" for n, s, ch in zip(g, guest["symbols"], guest["charges"])]
        mix += [f"{n} lennard-jones {e:.5f} {s:.5f}" if e > 0 else f"{n} none" for n, (e, s) in zip(g, guest["lj"])]
        x = np.array(guest["xyz"], float); x -= x.mean(0); Tc, Pc, w = guest["critical"]
        (d / f"{name}.def").write_text("\n".join(["# critical constants: Temperature [K], Pressure [Pa], Acentric factor", str(Tc), str(Pc), str(w),
            "# Number Of Atoms", str(len(g)), "# Number of groups", "1", "# G-group", "rigid", "# number of atoms", str(len(g)), "# atomic positions"]
            + [f"{i} {n} {a:.6f} {b:.6f} {e:.6f}" for i, (n, (a, b, e)) in enumerate(zip(g, x))]
            + ["# Chiral centers Bond BondDipoles Bend UrayBradley InvBend Torsion Imp.Torsion Bond/Bond Stretch/Bend Bend/Bend Stretch/Torsion Bend/Torsion IntraVDW IntraCoulomb",
               "0 {} 0 0 0 0 0 0 0 0 0 0 0 0 0".format(len(guest["bonds"])), "# Bond stretch: atom n1-n2, type, parameters"]
            + [f"{a} {b} RIGID_BOND" for a, b in guest["bonds"]] + ["# Number of config moves", "0"]) + "\n")
    (d / "pseudo_atoms.def").write_text(f"#number of pseudo atoms\n{len(rows)}\n#type print as chem oxidation mass charge polarization B-factor radii connectivity anisotropic anisotropic-type tinker-type\n" + "\n".join(rows) + "\n")
    (d / "force_field_mixing_rules.def").write_text(f"# general rule for shifted vs truncated\ntruncated\n# general rule tailcorrections\nno\n# number of defined interactions\n{len(mix)}\n# type interaction\n" + "\n".join(mix) + "\n# general mixing rule for Lennard-Jones\nLorentz-Berthelot\n")
    (d / "force_field.def").write_text("# rules to overwrite\n0\n# number of defined interactions\n0\n# mixing rules to overwrite\n0\n")


SEED = 1          # RASPA otherwise takes one from the clock, and no run could be repeated


def settings(f: Framework, cycles: int, start: int, T: float, cutoff: float) -> str:
    perp = 1 / np.linalg.norm(np.linalg.inv(f.cell), axis=0); n = np.ceil(2 * cutoff / perp).astype(int)
    return f"""SimulationType MonteCarlo
RandomSeed {SEED}
NumberOfCycles {cycles}
NumberOfInitializationCycles {start}
PrintEvery {max(cycles // 10, 1)}
Forcefield local
CutOffVDW {cutoff}
CutOffChargeCharge {cutoff}
ChargeMethod Ewald
EwaldPrecision 1e-6
UseChargesFromCIFFile yes
Framework 0
FrameworkName fw
UnitCells {n[0]} {n[1]} {n[2]}
HeliumVoidFraction 1.0
ExternalTemperature {T}
"""


def write_inputs(d: Path, f: Framework, q, guest: dict, name: str, cycles: int, T: float, cutoff: float):
    """One guest, Widom insertions only."""
    write_system(d, f, q, {name: guest})
    (d / "simulation.input").write_text(settings(f, cycles, 0, T, cutoff) + f"""Component 0 MoleculeName {name}
MoleculeDefinition local
WidomProbability 1.0
CreateNumberOfMolecules 0
""")


def write_mixture(d: Path, f: Framework, q, parts: dict, cycles: int, T: float, cutoff: float = CUTOFF):
    """Grand canonical run of several guests. parts: {name: (model, fugacity in Pa)}. The fugacities are given
    outright, so the gas-phase coefficients are 1 and RASPA's equation of state plays no part."""
    write_system(d, f, q, {n: g for n, (g, _) in parts.items()}); total = sum(p for _, p in parts.values()); ids = " ".join(map(str, range(len(parts))))
    (d / "simulation.input").write_text(settings(f, cycles, cycles // 4, T, cutoff) + f"ExternalPressure {total:.10e}\n\n" + "\n".join(f"""Component {k} MoleculeName {n}
MoleculeDefinition local
MolFraction {p / total:.10e}
FugacityCoefficient 1.0
TranslationProbability 1.0
RotationProbability 1.0
ReinsertionProbability 1.0
IdentityChangeProbability 1.0
NumberOfIdentityChanges {len(parts)}
IdentityChangesList {ids}
SwapProbability 2.0
CreateNumberOfMolecules 0
""" for k, (n, (_, p)) in enumerate(parts.items())))


def parse(txt: str) -> dict:
    """RASPA prints the Henry coefficient and the adsorption enthalpy with block errors."""
    k = re.search(r"Average Henry coefficient:\s+([-\d.eE+]+)\s+\+/-\s+([-\d.eE+]+)\s+\[mol/kg/Pa\]", txt)
    u = re.search(r"\[\w+\] Average\s+<U_gh>_1-<U_h>_0:\s+([-\d.eE+]+)\s+\+/-\s+([-\d.eE+]+)\s+\[K\]", txt)
    f = lambda m, i: float(m[i]) if m and np.isfinite(float(m[i])) else None
    return dict(henry_mol_kg_Pa=f(k, 1), henry_err=f(k, 2), u_ads_K=f(u, 1), u_ads_err_K=f(u, 2), finished="Simulation finished" in txt)


def widom(cid, guest, name, q=None, cycles=5000, T=298.0, cutoff=CUTOFF, path=None, keep=None):
    f = Framework(path or prov.ROOT / db.cif(cid))
    q = f.atoms.info.get("q") if q is None else q          # default: the PACMAN-DDEC6 charges in the database CIF
    if q is None or len(q) != f.n: return dict(coreid=cid, error="no charge for every atom")
    if miss := sorted(set(f.sym) - set(framework_lj())): return dict(coreid=cid, error=f"no Lennard-Jones parameters for {', '.join(miss)}")
    with tempfile.TemporaryDirectory(prefix="raspa_") as t:
        d = Path(t); write_inputs(d, f, q, guest, name, cycles, T, cutoff)
        env = dict(os.environ, RASPA_DIR=str(HOME), DYLD_LIBRARY_PATH=str(HOME / "lib"))
        r = subprocess.run([str(HOME / "bin/simulate"), "simulation.input"], cwd=d, env=env, capture_output=True, text=True)
        out = next(iter((d / "Output/System_0").glob("*.data")), None) if (d / "Output/System_0").exists() else None
        if out is None: return dict(coreid=cid, error=(r.stdout + r.stderr)[-300:])
        txt = out.read_text()
        if "Error" in r.stdout + r.stderr: return dict(coreid=cid, error=(r.stdout + r.stderr)[-300:])
        v = re.search(r"RASPA (\S+)", txt + r.stderr)
        return dict(coreid=cid, cycles=cycles, version=v[1] if v else None, raw=prov.keep_raw(prov.ROOT / keep, txt) if keep else None, **parse(txt))

