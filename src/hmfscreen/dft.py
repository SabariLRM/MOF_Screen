"""Stage 8: periodic PBE-D3(BJ) binding energies for the shortlist, as CP2K inputs ready to run.

A binding energy needs three relaxed calculations at identical settings: complex, bare
framework and free HMF. Inputs are written for all three and each is checked: every basis set
and potential is named in full and must exist in CP2K's own files with matching valence charge.
Energies stay None until the runs have been made. `bin/run.py dft parse` reads them back.
"""
from __future__ import annotations
import json, re
import numpy as np
from . import db, guests, prov, rank, widom
from .framework import Framework

CP2K, THREADS = "/opt/homebrew/bin/cp2k", 8                          # one process; its own basis and potential files are the ones in data/cp2k (same hashes)
CLOSED_SHELL = {"Al", "Zr", "Hf", "Ti", "Zn", "Si", "Mg"}           # an open-shell metal needs its spin state settled first
NEEDED, MAX_ATOMS = 3, 260                                          # frameworks; atoms with HMF
BSSE = "Not corrected for basis-set superposition. Give the counterpoise value with the energy, or state its size, before comparing frameworks."
EH = 2625.4996394799


def edge() -> float:
    """Shortest repeat allowed, A: HMF's longest van der Waals length, so that it cannot touch its own image."""
    return prov.load("results/target.json")["envelope_over_conformers"]["max_vdw_length_A"][1]


def entries(name) -> dict:
    """(element, full name) for every entry of a CP2K data file."""
    out = {}
    for l in (prov.ROOT / f"data/cp2k/{name}").read_text().splitlines():
        p = l.split()
        if len(p) > 1 and re.fullmatch(r"[A-Z][a-z]?", p[0]): out.setdefault(p[0], []).extend(p[1:])
    return out


def kinds(els) -> dict:
    """The one short-range double-zeta MOLOPT basis and PBE potential per element whose valence charges agree."""
    B, P = entries("BASIS_MOLOPT"), entries("GTH_POTENTIALS"); out = {}
    for e in sorted(els):
        b = {n for n in B.get(e, []) if re.fullmatch(r"DZVP-MOLOPT-SR-GTH-q\d+", n)}; p = {n for n in P.get(e, []) if re.fullmatch(r"GTH-PBE-q\d+", n)}; q = sorted({n.rsplit("q")[-1] for n in b} & {n.rsplit("q")[-1] for n in p})
        if len(q) != 1: raise ValueError(f"{e}: no unique basis and potential pair ({sorted(b)} with {sorted(p)})")
        out[e] = (f"DZVP-MOLOPT-SR-GTH-q{q[0]}", f"GTH-PBE-q{q[0]}")
    return out


def cp2k(name, sym, xyz, cellpar, run="GEO_OPT", ghost=None) -> str:
    """An input file. Atoms marked in `ghost` lend their basis functions and nothing else, for the counterpoise correction."""
    K = kinds(set(sym)); g = np.zeros(len(sym), bool) if ghost is None else np.asarray(ghost); label = [f"{s}_ghost" if x else s for s, x in zip(sym, g)]; c = " ".join(f"{x:.6f}" for x in cellpar[:3]); a = " ".join(f"{x:.6f}" for x in cellpar[3:])
    return f"""&GLOBAL
  PROJECT {name}
  RUN_TYPE {run}
  PRINT_LEVEL MEDIUM
&END GLOBAL
&FORCE_EVAL
  METHOD QUICKSTEP
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    POTENTIAL_FILE_NAME GTH_POTENTIALS
    CHARGE 0
    &MGRID
      CUTOFF 500
      REL_CUTOFF 60
      NGRIDS 5
    &END MGRID
    &QS
      METHOD GPW
      EPS_DEFAULT 1.0E-12
    &END QS
    &SCF
      SCF_GUESS ATOMIC
      EPS_SCF 1.0E-6
      MAX_SCF 200
      ADDED_MOS 20
      &DIAGONALIZATION
        ALGORITHM STANDARD
      &END DIAGONALIZATION
      &MIXING
        METHOD BROYDEN_MIXING
        ALPHA 0.2
        NBROYDEN 8
      &END MIXING
    &END SCF
    &PRINT
      &MO
        EIGENVALUES T
        OCCUPATION_NUMBERS T
        &EACH
          QS_SCF 0
        &END EACH
      &END MO
    &END PRINT
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
      &VDW_POTENTIAL
        POTENTIAL_TYPE PAIR_POTENTIAL
        &PAIR_POTENTIAL
          TYPE DFTD3(BJ)
          REFERENCE_FUNCTIONAL PBE
          PARAMETER_FILE_NAME dftd3.dat
          R_CUTOFF [angstrom] 16
        &END PAIR_POTENTIAL
      &END VDW_POTENTIAL
    &END XC
  &END DFT
  &PRINT
    &GRID_INFORMATION
    &END GRID_INFORMATION
  &END PRINT
  &SUBSYS
    &CELL
      ABC [angstrom] {c}
      ALPHA_BETA_GAMMA [deg] {a}
      PERIODIC XYZ
    &END CELL
    &COORD
""" + "\n".join(f"      {s} {x:.6f} {y:.6f} {z:.6f}" for s, (x, y, z) in zip(label, xyz)) + "\n    &END COORD\n" + "\n".join(f"    &KIND {l}\n      ELEMENT {l.split('_')[0]}\n      BASIS_SET {K[l.split('_')[0]][0]}\n      {'GHOST' if '_' in l else 'POTENTIAL ' + K[l][1]}\n    &END KIND" for l in sorted(set(label))) + """
  &END SUBSYS
&END FORCE_EVAL
""" + ("" if run == "ENERGY" else """&MOTION
  &GEO_OPT
    TYPE MINIMIZATION
    OPTIMIZER LBFGS
    MAX_ITER 300
  &END GEO_OPT
&END MOTION
""")


def parse(txt: str) -> dict:
    """Last energy, last gap and whether both the SCF and, if one was asked for, the geometry converged. A run whose any SCF step failed is not converged."""
    e = re.findall(r"ENERGY\| Total FORCE_EVAL[^\n]*?(-?\d+\.\d+)[ \t]*$", txt, re.M); g = re.findall(r"HOMO - LUMO gap \[eV\]\s*:?\s+(-?\d+\.\d+)|MO\| Band gap:.*?(-?\d+\.\d+) eV", txt); a = re.search(r"\[ABORT\][^\n]*\n(.*?)\n\s*\*{5}", txt, re.S)
    bad = bool(re.search(r"SCF run NOT converged", txt)) or bool(a); single = re.search(r"GLOBAL\| Run type\s+ENERGY\b", txt); done = ("SCF run converged" if single else "GEOMETRY OPTIMIZATION COMPLETED") in txt and "PROGRAM ENDED AT" in txt; d3 = re.findall(r"Dispersion energy:\s+(-?\d+\.\d+)", txt)
    t = re.search(r"Number of threads for this process\s+(\d+)", txt); r = re.search(r"Total number of message passing processes\s+(\d+)", txt); v = re.search(r"CP2K version (?:string:\s+CP2K version )?([\d.]+)", txt)
    return dict(energy_Eh=float(e[-1]) if e and done and not bad else None, dispersion_Eh=float(d3[-1]) if d3 else None, gap_eV=float(g[-1][0] or g[-1][1]) if g else None, converged=done and not bad, reason=re.sub(r"[\s*]+", " ", a[1]).strip() if a else None, ranks=int(r[1]) if r else None, threads=int(t[1]) if t else None, version=v[1] if v else None)


def starting_point(f: Framework, mult):
    """Lowest classical energy among 300,000 insertions. The force field only supplies a starting geometry; its energy is not kept."""
    H = widom.Host(f); rng = np.random.default_rng(5); best = (np.inf, None)
    for k in range(3):
        g = guests.model("HMF", k); x = np.array(g["xyz"]); x = x - x.mean(0)
        for _ in range(4):
            p, r = rng.random((25000, 3)) @ H.h, widom.rotations(rng, 25000); u = H.energy(g, p, r); i = int(np.argmin(u))
            if u[i] < best[0]: best = (float(u[i]), p[i] + x @ r[i].T)
    return best[1] if best[1] is not None else None


def prepare(cid) -> dict:
    f = Framework(prov.ROOT / db.cif(cid)); perp = 1 / np.linalg.norm(np.linalg.inv(f.cell), axis=0); m = np.ceil(edge() / perp).astype(int); big = f.atoms.repeat(m); x = starting_point(f, m); hs = guests.model("HMF")["symbols"]
    d = prov.ROOT / "dft" / re.sub(r"[\[\]]", "_", cid); d.mkdir(parents=True, exist_ok=True); fs, cell = big.get_chemical_symbols(), big.cell.cellpar()
    jobs = dict(complex=(fs + hs, np.vstack([big.positions, x])), framework=(fs, big.positions), hmf=(hs, x)); files = {}
    for n, (s, p) in jobs.items(): (d / f"{n}.inp").write_text(cp2k(n, s, p, cell)); files[n] = str((d / f"{n}.inp").relative_to(prov.ROOT))
    return dict(atoms=len(fs) + 15, supercell=m.tolist(), inputs=files, input_sha256={n: prov.sha256(prov.ROOT / p) for n, p in files.items()}, command=command(d.relative_to(prov.ROOT)))


def command(d) -> str:
    return f'for j in complex framework hmf; do rm -f {d}/$j.out; (cd {d} && OMP_NUM_THREADS={THREADS} {CP2K} -i $j.inp -o $j.out); done; .venv/bin/python bin/run.py dft parse'


def results(prep) -> dict:
    """What the three output files say, if they are there."""
    out = {}
    for n, p in prep["inputs"].items():
        o = (prov.ROOT / p).with_suffix(".out"); out[n] = dict(parse(o.read_text(errors="replace")), raw=prov.keep_raw(prov.ROOT / f"results/raw/dft/{o.parent.name}_{n}.out.gz", o.read_text(errors="replace"))) if o.exists() else dict(energy_Eh=None, converged=False, reason="not run")
    E = [out[n]["energy_Eh"] for n in ("complex", "framework", "hmf")]; return dict(runs=out, binding_kJ_mol=(E[0] - E[1] - E[2]) * EH if all(e is not None for e in E) else None)


def candidates() -> list:
    """The highest-ranked frameworks a single k-point, closed-shell calculation can treat."""
    out = []
    for r in rank.ranked("A_as_received")["supported"]:
        f = Framework(prov.ROOT / db.cif(r["coreid"])); n = int(np.prod(np.ceil(edge() * np.linalg.norm(np.linalg.inv(f.cell), axis=0)))) * f.n + 15; m = set(np.array(f.sym)[f.metal])
        if n <= MAX_ATOMS and m <= CLOSED_SHELL and not r["metal_contacts"]: out.append(r["coreid"])
        if len(out) == NEEDED: break
    return out


def main(args):
    h = prov.hashes([*rank.FILES, "data/cp2k/BASIS_MOLOPT", "data/cp2k/GTH_POTENTIALS", "src/hmfscreen/dft.py", "results/guests.json"]); p = prov.ROOT / "results/dft.json"
    prep = json.loads(p.read_text())["output"]["frameworks"] if args[:1] == ["parse"] else {c: prepare(c) for c in candidates()}
    out = {c: dict({k: v for k, v in x.items() if k not in ("runs", "binding_kJ_mol")}, **results(x)) for c, x in prep.items()}; done = [c for c, x in out.items() if x["binding_kJ_mol"] is not None]
    prov.write_record(p, stage="s8_dft", command="bin/run.py dft", tool="CP2K PBE-D3(BJ)/DZVP-MOLOPT-SR-GTH, 500 Ry", tool_version=next((r["version"] for x in out.values() for r in x["runs"].values() if r.get("version")), "not run"), inputs=h,
        output=dict(frameworks=out, finished=done, status="complete" if len(done) == len(out) else "inputs written, energies not computed", reason=None if done else "Time. One energy of ZIF-8 with one HMF, 153 atoms, took 267 s here, and a relaxation needs one at every step, for three structures per framework. Each framework has its command.", bsse=BSSE, desolvation="Not included. These are gas-phase binding energies; desolvation enters only in stage 6."))
    print(json.dumps({c: dict(atoms=x["atoms"], supercell=x["supercell"], binding=x["binding_kJ_mol"]) for c, x in out.items()}, indent=1))
