"""The expensive calculations: how strongly HMF, levulinic acid and water are held, from rank 1 downward, one job at a time.

Every number from here is an UNVALIDATED BINDING ESTIMATE. It is added beside the ranking and never changes it.

bind   One method for all three molecules. The classical model finds places in the rigid, dry framework (up to three shapes of the
       molecule); the machine-learned potential UMA picks among the best of them and relaxes the molecule there. The framework's
       hydrogens are first moved to the bond lengths that neutron diffraction finds. The energy
       is that of framework and molecule together minus that of the same atoms with every link between the two cut. No solvent, no
       strain of the molecule, no zero-point energy, 0 K. This recipe came within its limit of PBE-D3(BJ) for these three
       molecules in ZIF-8 and UiO-66 (results/ml_dft.json). Against measured isotherms UMA fails (TESTED below), so this is not a prediction of uptake.
dft    PBE-D3(BJ) with counterpoise correction at the same geometry, where the framework is small and has no open-shell metal.
       It shows how far UMA can be trusted for that framework.

A framework is finished before the next one is started. Every finished job is stored, so a stopped queue goes on with the first
job that is missing. A job that fails is recorded with its reason and the queue goes on.
"""
from __future__ import annotations
import math, os, shutil, subprocess, tempfile, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from ase.data import atomic_numbers, covalent_radii
from ase.geometry import cellpar_to_cell
from ase.neighborlist import neighbor_list
from .. import db, dft, guests, ml, prov, raspa, sampling, widom
from ..framework import RVDW
from . import judge, pores, props, store
from .settings import cfg, key, say

GUESTS = ("HMF", "levulinic_acid", "water")
LABEL = "UNVALIDATED BINDING ESTIMATE"
CUTOFF_RY = 500          # plane-wave cutoff of the inputs that dft.cp2k() writes
XH = {"C": 1.089, "N": 1.015, "O": 0.993}          # A, mean bond lengths to hydrogen from neutron diffraction, 10.1107/S0108768110012048
# The next two are checked against dev/hydrogen_test.json and dev/start_test.json by the tests.
TESTED = "UMA fails its test against measured isotherms: with such hydrogens it comes within the limit for NU-1000 but misses ZIF-8's by far, and both have to be met. So it does not predict uptake."
STARTS = "The queue relaxes only the best of twenty places that the classical model proposes, and that can miss a much better one. In two of the frameworks where HMF and levulinic acid differ most, the weaker molecule was started again from the hydrogen bond that the other had found (`dev/start_test.py`). It gained 20 and 29 kJ/mol: in 437-MOF HMF's lead fell from 27 to 8 kJ/mol, and in ERARUM levulinic acid's lead of 29 vanished. An energy here can therefore be too weak by as much, and the difference between two molecules says nothing about selectivity."
WHY_NOT = {"levulinate": "At pH 7 levulinic acid is the levulinate ion. A single ion in a periodic cell needs a counterion or a charge correction, and neither UMA's task nor the classical model was tested for ions."}


def simulation() -> str:
    """What the tests of the classical model allow, in words."""
    from ..report_text import filled_short
    say = "The classical model misses the first slope of both measured HMF isotherms (ZIF-8 and NU-1000). "
    try: r = prov.load("results/filled_pores.json")
    except (FileNotFoundError, prov.StaleRecord): return say + "Its test with filled pores has not been run."
    return say + filled_short(dict(filled_pores=r))


def no_gcmc() -> str: return f"GCMC and MD are not in the queue, because a model has to pass every test against measured isotherms first. {simulation()}"


class NotPossible(RuntimeError): pass


def limits() -> dict: return cfg()["heavy"]


def tasks() -> list: return [("bind", g) for g in GUESTS] + [("dft", g) for g in GUESTS]


def keys(s) -> dict:
    """What a stored heavy result depends on besides the structure."""
    g, l = prov.sha256(prov.ROOT / "results/guests.json"), limits(); b = key(bind, normal, XH, start, box, sampling, sampling.SRC, widom, widom.SRC, props.lj, props.UFF, raspa.framework_lj, raspa.spce, prov.sha256(prov.ROOT / "bin/uma_run.py"), prov.cfg("uma")["sha256"], prov.cfg("uma")["task"], g, l["widest_image_A"], l["uma_atoms"], s.key["pacman"])
    return {("bind", x): b for x in GUESTS} | {("dft", x): key(b, single_points, dft.cp2k, dft.parse, too_big, memory, grid_points, l["dft_atoms"], l["dft_memory_GiB"], sorted(dft.CLOSED_SHELL)) for x in GUESTS}


def box(f, q) -> tuple:
    """The cell repeated until a molecule cannot touch its own images, with its charges."""
    w = 1 / np.linalg.norm(np.linalg.inv(f.cell), axis=0); m = np.maximum(1, np.ceil(limits()["widest_image_A"] / w)).astype(int); return f.atoms.repeat(tuple(int(x) for x in m)), np.tile(q, int(np.prod(m)))


def normal(a):
    """The framework with every hydrogen on carbon, nitrogen or oxygen moved along its bond to the length that neutron diffraction finds. X-rays see a hydrogen's electrons, which lean
    towards its neighbour, so most crystal files have it 0.1 to 0.15 A too close. That misleads UMA: in ZIF-8 the energy of HMF changed by 23 kJ/mol through it, with DFT by 1 (dev/hydrogen_test.py)."""
    a, s = a.copy(), np.array(a.get_chemical_symbols()); i, j, d, v = neighbor_list("ijdD", a, 1.35); X = a.positions.copy(); best = {}
    for t in np.flatnonzero((s[i] == "H") & np.isin(s[j], list(XH))):
        if d[t] < best.get(i[t], (9.0,))[0]: best[i[t]] = (d[t], t)
    for h, (_, t) in best.items(): X[h] += v[t] * (1 - XH[s[j[t]]] / d[t])
    a.positions = X; return a


def start(ex, path, guest, most=20) -> list:
    """The best classical placements of up to three shapes of a molecule, no two alike: (energy in kJ/mol, coordinates, shape)."""
    out = []
    for k, m in enumerate(ml.shapes(guest)[:3]):
        S = sampling.find_sites(ex, path, m, 298.0, 1 + 1000 * k, n=25_000, workers=8); P, Q, u, _ = sampling.pool(sampling.host(path), m, S, 50_000, 7 + k); x = np.array(m["xyz"], float); x = x - x.mean(0)
        for j in np.argsort(u)[:400]: out.append((float(u[j]) * ml.R / 1000, P[j] + x @ Q[j].T, k))
    out.sort(key=lambda t: t[0]); keep = []
    for t in out:
        if all(np.sqrt(((t[1] - v[1]) ** 2).sum(1).mean()) > 0.7 for v in keep): keep.append(t)
        if len(keep) == most: break
    return keep


def uma(*a, **k) -> dict:
    """UMA with a cap on the graphics memory PyTorch may hold. Without it, a cell of 573 atoms that needs 6.5 GiB took 18 and pushed other programs out to disk."""
    m = limits()["graphics_memory"]; os.environ.update(PYTORCH_MPS_HIGH_WATERMARK_RATIO=str(m["share"]), PYTORCH_MPS_LOW_WATERMARK_RATIO=str(m["share"] / 2))
    try: return ml.uma(*a, **k)
    except RuntimeError as e:
        if "out of memory" in str(e): raise NotPossible(f"{len(a[0])} atoms need more graphics memory than UMA may take on this computer, {m['share']:.0%} of the recommended working set") from None
        raise


def bind(text, q, guest) -> dict:
    """The binding estimate of one molecule in one framework."""
    f = pores.load(text); a, q = box(f, np.array(q)); a, n = normal(a), len(a)
    if n > limits()["uma_atoms"]: raise NotPossible(f"{n} atoms in the cell that keeps a molecule away from its images, more than the {limits()['uma_atoms']} this computer's memory takes")
    with tempfile.TemporaryDirectory(prefix="bind_") as d, props.every_element(), ProcessPoolExecutor(8, initializer=props.extend) as ex:
        p = Path(d, "host.cif"); p.write_text(db.cif_text(a, q, "host")); G = start(ex, str(p), guest)
    if not G: raise NotPossible("no place without overlap in 2.4 million random placements")
    sym = [*a.get_chemical_symbols(), *ml.shapes(guest)[0]["symbols"]]; g = ml.is_guest(n, len(sym) - n); X = [np.vstack([a.positions, x]) for _, x, _ in G]; first = {k: next(j for j, t in enumerate(G) if t[2] == k) for k in {t[2] for t in G}}; at = sorted(first.values())
    z = uma(sym, a.cell, X, guest=g, apart_at=np.array(at)); zero = {G[j][2]: z["apart"][i] for i, j in enumerate(at)}; e = np.array([z["energy"][j] - zero[t[2]] for j, t in enumerate(G)]); b = int(e.argmin())
    r = uma(sym, a.cell, [X[b]], relax=g, guest=g, fmax=limits()["force_eV_A"], steps=limits()["steps"]); x = r["positions"][0]; m = x[g]; inv = np.linalg.inv(np.array(a.cell)); near = []
    for j, s in enumerate(ml.shapes(guest)[0]["symbols"]):
        v = a.positions - m[j]; v -= np.rint(v @ inv) @ np.array(a.cell); t = np.linalg.norm(v, axis=1) - np.array([RVDW[y] for y in a.get_chemical_symbols()]) - RVDW[s]; k = int(t.argmin())
        if t[k] < 0: near.append((round(float(np.linalg.norm(v[k])), 2), f"{s}{j + 1}-{sym[k]}"))
    return dict(label=LABEL, energy_kJ_mol=float(r["energy"][0] - r["apart"][0]), converged=bool(r["fmax_eV_A"][0] <= limits()["force_eV_A"]), largest_force_eV_A=float(r["fmax_eV_A"][0]), steps=int(r["steps"][0]), before_relaxing_kJ_mol=float(e[b]), classical_at_start_kJ_mol=G[b][0], starts=len(G), shape=G[b][2], atoms=n, cell=np.round(a.cell.cellpar(), 6).tolist(),
                symbols=sym, n_host=n, xyz=np.round(x, 5).tolist(), contacts_inside_van_der_Waals_radii=[f"{t} {d} A" for d, t in sorted(near)[:8]], method="UMA uma-s-1p2p1, task odac, links between framework and molecule cut for the zero; the framework's hydrogens at neutron bond lengths; molecule relaxed in the rigid framework from the best of the classical placements", protonation="neutral molecule", solvent="none")


def touching(b) -> str | None:
    """What a stored geometry shows beyond ordinary contact. A bond to the framework, to a metal above all, or a proton that both sides share is chemistry
    rather than adsorption, and UMA's strongest numbers come from such places."""
    if "xyz" not in b: return None
    sym, n, X, H = b["symbols"], b["n_host"], np.array(b["xyz"]), np.array(cellpar_to_cell(b["cell"])); r = np.array([covalent_radii[atomic_numbers[s]] for s in sym]); inv = np.linalg.inv(H); out = []
    for g in range(n, len(sym)):
        v = X[:n] - X[g]; v -= np.rint(v @ inv) @ H; d = np.linalg.norm(v, axis=1); h = (np.array(sym[:n]) == "H") | (sym[g] == "H")
        for k in np.flatnonzero(np.where(h, d < 1.5, d < 1.25 * (r[:n] + r[g]))): out.append((float(d[k]), f"proton shared between the molecule's {sym[g]} and the framework's {sym[k]}, {d[k]:.2f} A" if h[k] else f"{sym[g]} bound to {sym[k]}, {d[k]:.2f} A"))
    return "; ".join(t for _, t in sorted(out)[:3]) or None


def grid_points(cell) -> int:
    """Points of CP2K's finest density grid. Every edge gets as many as its own length needs, whatever the angles, so a slanted cell needs more of them than its volume suggests.
    Reproduces the grids that CP2K printed for six cells of this project."""
    G = math.sqrt(CUTOFF_RY) / 0.529177210903          # largest wave number, 1/A
    def fast(n):
        """The next number that a fast Fourier transform likes: no prime factor above 5."""
        while True:
            k = n
            for p in (2, 3, 5):
                while k % p == 0: k //= p
            if k == 1: return n
            n += 1
    return math.prod(fast(2 * int(float(e) * G / (2 * math.pi)) + 1) for e in np.linalg.norm(np.array(cell, float), axis=1))


def memory(atoms, points) -> float:
    """GiB that one CP2K run of the queue needs at its peak. Fitted to five runs with these settings: 0.99, 2.34 and 4.69 GiB for 3 atoms on 1.26, 3.38 and 7.08 million grid points,
    2.68 GiB for 81 atoms on 3.38 million and 11.0 GiB for 255 atoms on 13.8 million. A run that was not fitted, 177 atoms on 27 million, took 18 to 19; the formula gives 18.5.
    The density grid takes most of it, and it covers the pores as well. The rest are matrices."""
    return 0.194 + 0.639e-6 * points + 3.37e-5 * atoms ** 2


def too_big(atoms, points) -> str | None:
    """Why CP2K cannot treat a cell on this computer, if so. atoms: molecule included."""
    L = limits(); g = memory(atoms, points or 0)
    if atoms > L["dft_atoms"]: return f"{atoms:,} atoms with the molecule, more than the {L['dft_atoms']} that CP2K handles here in reasonable time"
    return f"about {g:.0f} GiB of memory for {points / 1e6:.0f} million grid points, more than the {L['dft_memory_GiB']:g} that CP2K may take here" if g > L["dft_memory_GiB"] else None


def single_points(name, b, folder, seconds) -> dict:
    """Counterpoise-corrected PBE-D3(BJ) interaction energy at the geometry of a binding estimate. Each of the three runs is a checkpoint of its own."""
    odd = sorted(set(b["symbols"][:b["n_host"]]) - dft.CLOSED_SHELL - {"H", "B", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I", "Si"})
    if odd: raise NotPossible(f"{', '.join(odd)}: a metal whose spin state or basis set would have to be settled first")
    J = {t: x for t, x in ml.cp2k_jobs({name: dict(symbols=b["symbols"], xyz=b["xyz"], n_host=b["n_host"], cell=b["cell"])}).items() if t.endswith(("complex", "full_basis"))}; E, D, runs = {}, {}, {}
    there = lambda t: (i := folder / f"{t}.inp").exists() and i.read_text() == J[t] and (o := folder / f"{t}.out").exists() and dft.parse(o.read_text(errors="replace"))["converged"]
    if not all(map(there, J)) and (why := too_big(len(b["symbols"]), grid_points(cellpar_to_cell(b["cell"])))): raise NotPossible(why)          # finished runs are read whatever the estimate says now
    folder.mkdir(parents=True, exist_ok=True)
    for t, x in J.items():
        i, o = folder / f"{t}.inp", folder / f"{t}.out"
        if not there(t):
            o.unlink(missing_ok=True); i.write_text(x); subprocess.run([ml.CP2K, "-i", i.name, "-o", o.name], cwd=folder, env={**os.environ, "OMP_NUM_THREADS": str(dft.THREADS)}, capture_output=True, text=True, timeout=seconds)
            for w in folder.glob(f"{t}-RESTART.wfn*"): w.unlink()
        r = dft.parse(o.read_text(errors="replace")) if o.exists() else dict(converged=False, reason="CP2K wrote nothing")
        if not r["converged"]: raise RuntimeError(f"{t} did not converge: {r.get('reason') or 'see its output'}")
        k = "ab" if t.endswith("complex") else "a" if "host" in t[len(name.replace(' ', '_')):] else "b"; E[k], D[k], runs[t] = r["energy_Eh"], r["dispersion_Eh"], dict(input_sha256=prov.sha256(i), output_sha256=prov.sha256(o), version=r["version"], gap_eV=r["gap_eV"])
    e = (E["ab"] - E["a"] - E["b"]) * dft.EH; return dict(label=LABEL, energy_kJ_mol=e, dispersion_part_kJ_mol=(D["ab"] - D["a"] - D["b"]) * dft.EH, uma_minus_dft_kJ_mol=b["energy_kJ_mol"] - e, runs=runs, folder=str(folder), method="CP2K, PBE-D3(BJ)/DZVP-MOLOPT-SR-GTH, 500 Ry, counterpoise-corrected, at UMA's geometry")


def job(s, i, task, guest) -> dict:
    """One job of the queue, with its failures turned into records."""
    t = time.time(); L = limits()
    try:
        with store.limit(L["job_hours"] * 3600):
            if guest in getattr(s, "unavailable", ()): raise NotPossible(f"{guest.replace('_', ' ')} could not be verified against PubChem")
            if task == "bind":
                q = s.st.get("pacman", i) or {}
                if "q" not in q: raise NotPossible(f"no charges: {q.get('not_assessed', 'not computed')}")
                r = bind(s.st.cif(i), q["q"], guest)
            else:
                b = s.st.get(f"bind_{guest}", i) or {}
                if "energy_kJ_mol" not in b: raise NotPossible("there is no geometry to calculate")
                r = single_points(f"{i} {guest}", b, s.out / "heavy" / i, L["job_hours"] * 3600)
    except NotPossible as e: r = dict(not_assessed=str(e), kind="not applicable")
    except store.TookTooLong: r = dict(not_assessed=f"stopped after {L['job_hours']:g} h", kind="failed")
    except Exception as e: r = dict(not_assessed=f"{type(e).__name__}: {str(e)[-300:]}", kind="failed")
    return dict(r, seconds=round(time.time() - t, 1), finished=time.strftime("%Y-%m-%d %H:%M"))


def size(text) -> dict:
    """Atoms in the cell that keeps a molecule away from its own images."""
    f = pores.load(text); a = box(f, np.zeros(f.n))[0]; return dict(atoms=len(a), volume_A3=float(a.get_volume()), grid_points=grid_points(a.cell))


def hopeless(s, i, task="bind") -> str | None:
    """Why a job that has not run cannot be done on this computer, as far as the framework's size and metals tell."""
    if not hasattr(s, "heavy_size"): s.heavy_size = {k: r for k, r in s.st.all("heavy_size") if "atoms" in r}
    if i not in s.heavy_size: return None
    n, L = s.heavy_size[i]["atoms"], limits()
    if n > L["uma_atoms"]: return f"{n:,} atoms in the cell that keeps a molecule away from its images, more than the {L['uma_atoms']:,} this computer's memory takes"
    if task == "dft" and (why := too_big(n + 3, s.heavy_size[i].get("grid_points"))): return why          # water has three atoms, the other two more
    odd = sorted(set(s.fact(i)["metals"]) - dft.CLOSED_SHELL) if task == "dft" else []; return f"{', '.join(odd)}: a metal whose spin state or basis set would have to be settled first" if odd else None


def found(s, i) -> dict:
    """{molecule: binding estimate} of a framework, whatever is stored under the present settings."""
    if not hasattr(s, "heavy_keys"): s.heavy_keys = keys(s); s.heavy_have = {t: s.st.keys("_".join(t)) for t in tasks()}
    return {g: s.st.get(f"bind_{g}", i) for g in GUESTS if s.heavy_have["bind", g].get(i) == s.heavy_keys["bind", g]}


def queue(s) -> list:
    """Every job of every ranked framework, in the order in which they are done: [(rank row, task, molecule)]."""
    return [(r, *t) for r in sorted(s.ranking, key=lambda r: r["rank"]) for t in tasks()]


def machine() -> dict:
    """What there is to work with, read just before the queue starts."""
    mem = int(subprocess.run(["sysctl", "-n", "hw.memsize"], capture_output=True, text=True).stdout or 0) / 2**30 if shutil.which("sysctl") else None
    return dict(cores=os.cpu_count(), memory_GiB=mem and round(mem, 1), free_disk_GiB=round(shutil.disk_usage(prov.ROOT).free / 2**30, 1), load=[round(x, 1) for x in os.getloadavg()], cp2k=Path(ml.CP2K).exists(), uma=(prov.ROOT / prov.cfg("uma")["weights"]).exists() and ml.PY.exists())


def told(m) -> str: return f"{m['cores']} processor cores, {m['memory_GiB'] or 'unknown'} GiB of memory and {m['free_disk_GiB']} GiB of free disk; CP2K {'found' if m['cp2k'] else 'not found'}, UMA {'found' if m['uma'] else 'not found'}; load {m['load'][0]} when the queue began"


def run(s, hours, out, extra=None, work=None, pilot=False) -> dict:
    """Work through the queue until it is done or the time is used up. Then, for `extra` hours, only the binding estimates of the ranks that follow. The pilot tries only the first framework's."""
    work = work or job; s.heavy_keys = keys(s); s.heavy_have = {t: s.st.keys("_".join(t)) for t in tasks()}; m = machine(); say(f"heavy queue: {len(s.ranking)} frameworks, {hours:g} h; {m}"); end = time.time() + hours * 3600; Q, why = queue(s), "every job was done"; n = 0
    def go(todo, end):
        nonlocal n
        for r, task, g in todo:
            t, i = (task, g), r["id"]
            if s.heavy_have[t].get(i) == s.heavy_keys[t]: continue
            if time.time() > end: return f"the time set for it ({hours:g} h) was used up" if hours else "no time was given to it"
            if shutil.disk_usage(prov.ROOT).free < limits()["disk_GiB"] * 2**30: return f"less than {limits()['disk_GiB']} GiB of disk left"
            x = work(s, i, task, g); s.st.put("_".join(t), [(i, s.heavy_keys[t], x)]); s.heavy_have[t][i] = s.heavy_keys[t]; n += 1
            say(f"  rank {r['rank']} {i} {task} {g}: " + (f"{x['energy_kJ_mol']:.1f} kJ/mol" if "energy_kJ_mol" in x else x["not_assessed"][:120]) + f", {x.get('seconds', 0):.0f} s"); listing(s, out)
    why = go(Q, end) or why
    if extra and why != "every job was done": go([q for q in Q if q[1] == "bind"][:len(GUESTS) if pilot else None], time.time() + extra * 3600)
    if pilot: why = "the pilot only tries it out on the first framework"
    last = None if hours or n or pilot else s.st.get("heavy_note", "last"); s.heavy_note = last or dict(stopped_because=why, jobs_done_now=n, machine=m)          # a run without time only rewrites the tables, and says how the last one with time ended
    if not pilot: s.st.put("heavy_note", [("last", "-", s.heavy_note)])
    listing(s, out); return s.heavy_note


def progress(s) -> dict:
    """How far down the ranking the queue is complete, and what comes next."""
    done = lambda r, t: s.heavy_have[t].get(r["id"]) == s.heavy_keys[t]; full = 0; nxt = None
    for r in sorted(s.ranking, key=lambda r: r["rank"]):
        if miss := [t for t in tasks() if not done(r, t)]: nxt = dict(rank=r["rank"], mof_id=r["id"], task=" ".join(miss[0])); break
        full = r["rank"]
    k = 0
    for r in sorted(s.ranking, key=lambda r: r["rank"]):
        if not all(done(r, ("bind", g)) for g in GUESTS): break
        k = r["rank"]
    return dict(highest_rank_complete=full, highest_rank_with_binding_estimates=k, next=nxt, ranked=len(s.ranking), jobs=len(s.ranking) * len(tasks()), jobs_done=sum(done(r, t) for r in s.ranking for t in tasks()))


def agreement(s) -> dict | None:
    """How far UMA is from DFT in the frameworks where the queue did both, each energy and the lead of HMF over levulinic acid."""
    D = {g: {r["id"]: x["uma_minus_dft_kJ_mol"] for r in s.ranking if s.heavy_have["dft", g].get(r["id"]) == s.heavy_keys["dft", g] and "uma_minus_dft_kJ_mol" in (x := s.st.get(f"dft_{g}", r["id"]) or {})} for g in GUESTS}
    d = [v for x in D.values() for v in x.values()]; lead = [D["HMF"][i] - D["levulinic_acid"][i] for i in D["HMF"].keys() & D["levulinic_acid"].keys()]; rms = lambda v: float(np.sqrt(np.mean(np.square(v)))) if v else None
    return dict(energies=len(d), frameworks=len(set().union(*D.values())), rms_kJ_mol=rms(d), largest_kJ_mol=max(map(abs, d)), leads=len(lead), lead_rms_kJ_mol=rms(lead), limit_kJ_mol=prov.cfg("thresholds")["ml_energy_error"]["value_kJ_mol"]) if d else None


def agreed(a) -> str:
    """The same in words."""
    if not a: return "**UMA against DFT.** No ranked framework has both yet."
    t = f"**UMA against DFT.** In {a['energies']} energies of {a['frameworks']} ranked framework{'s' * (a['frameworks'] > 1)} UMA is off by {a['rms_kJ_mol']:.1f} kJ/mol (root mean square), {a['largest_kJ_mol']:.1f} at most. The limit it was held to in ZIF-8 and UiO-66 is {a['limit_kJ_mol']:g}, "
    t += "so it keeps to it here as well." if a["rms_kJ_mol"] <= a["limit_kJ_mol"] else "so the agreement found there does not hold in general."
    return t + (f" The lead of HMF over levulinic acid is off by {a['lead_rms_kJ_mol']:.1f} kJ/mol in {a['leads']} frameworks at the same places; which places are found matters more." if a["leads"] else "")


def incomplete(s) -> list:
    """The estimates that rest on a file whose hydrogens or ions do not add up."""
    have = [r for r in s.ranking if any("energy_kJ_mol" in b for b in found(s, r["id"]).values())]; bad = sorted(r["rank"] for r in have if "charge" in getattr(s, "warned", {}).get(r["id"], {})); say = ", ".join(map(str, bad[:20])) + (" and others" if len(bad) > 20 else "")
    return [f"- **Incomplete files.** {len(bad)} of the {len(have)} frameworks with an estimate carry the warning `charge` (rank {say}): hydrogens or ions are missing from the file, or it cannot be told whether they are. UMA is then given a framework that does not exist in that form. A bare oxygen on a metal node can hold an acid too strongly."] if bad else []


def listing(s, out) -> None:
    """heavy_computation_queue.csv and its summary, as things stand."""
    from . import outputs
    found(s, ""); rows = []
    for r, task, g in queue(s):
        i, t = r["id"], (task, g); have = s.heavy_have[t].get(i) == s.heavy_keys[t]; x = s.st.get("_".join(t), i) if have else {}; no = None if have else hopeless(s, i, task); v = s.verdicts[i]; case = [judge.CASE[k] for k in judge.CASE if v["cases"][k]["status"] == judge.PASS]
        if g == "levulinic_acid": case = [c for c in case if c == "pH 2.2"] or ["neither: neutral acid, for comparison only"]
        rows.append(dict(rank=r["rank"], mof_id=i, name=", ".join(r["names"]) or None, operating_case=" and ".join(case), task={"bind": "UMA binding estimate", "dft": "DFT check"}[task], molecule=g, status="not applicable" if no else "queued" if not have else x.get("kind", "failed") if "not_assessed" in x else "completed", result_kJ_mol_UNVALIDATED=x.get("energy_kJ_mol"), checkpoint=f"store.sqlite, stage {task}_{g}" if have else None, reason=no or x.get("not_assessed"), seconds=x.get("seconds"), finished=x.get("finished")))
        if t == ("bind", "levulinic_acid") and v["cases"]["B"]["status"] == judge.PASS: rows.append(dict(rows[-1], operating_case="pH 7", molecule="levulinate", status="not applicable", result_kJ_mol_UNVALIDATED=None, checkpoint=None, reason=WHY_NOT["levulinate"], seconds=None, finished=None))
    outputs.table(out / "heavy_computation_queue.csv", rows); p = progress(s); R = sorted(s.ranking, key=lambda r: r["rank"]); big = [(k, sum(hopeless(s, r["id"]) is not None for r in R[:k])) for k in dict.fromkeys((10, 25, 100, len(R))) if k <= len(R)] if R else []; note = getattr(s, "heavy_note", None) or s.st.get("heavy_note", "last") or {}; n = lambda st: sum(x["status"] == st for x in rows); ions = sum(x["molecule"] == "levulinate" for x in rows)
    outputs.text(out / "heavy_computation.md", "\n".join(["# Heavy calculations", "", f"Every energy here is an {LABEL}. It stands beside the ranking and never changes it.", "",
        "- **Binding estimate.** One method for HMF, levulinic acid and water. A classical model finds places for the molecule in the rigid, dry framework; the machine-learned potential UMA picks the best of them and relaxes the molecule there. The framework's hydrogens are first moved to the bond lengths that neutron diffraction finds (10.1107/S0108768110012048), because X-rays place them about 0.14 A too close to their atoms, which misleads UMA. The energy is that of framework and molecule together minus that of the same atoms with every link between the two cut. It leaves out solvent, strain of the molecule and temperature. For these three molecules in ZIF-8 and UiO-66 this recipe came within its set limit of DFT energies corrected for basis-set overlap. " + TESTED,
        "- **More than adsorption.** A relaxed molecule that ends up bound to a framework atom, or shares a proton with it, is marked as such in the tables: its energy is that of a reaction with a dry framework, not of adsorption from water. Bound means closer than 1.25 times the sum of the covalent radii, shared means a hydrogen within 1.5 A; both limits are judgement calls.",
        "- **DFT check.** PBE-D3(BJ) with counterpoise correction at the same geometry, where the framework is small and has no open-shell metal.", f"- {agreed(agreement(s))}", f"- **Starting places.** {STARTS}", *incomplete(s), "- **Order.** The queue follows the overall order (`rank` in `ranking.csv`), in which a framework counts that passes at either pH. `rank_pH_2.2` and `rank_pH_7` stand beside it, and `operating_case` in the queue's table names the feeds that a line is for. One calculation serves both feeds, because the molecules are neutral in it; levulinate at pH 7 has its own lines. A framework is finished before the next one starts. A stopped queue goes on with the first missing job; a failed job is recorded with its reason and the queue goes on.", "", f"- Ranked frameworks: {p['ranked']:,}. Jobs: {p['jobs']:,}, of which {n('completed'):,} completed, {n('failed'):,} failed, {n('not applicable') - ions:,} not applicable to their framework, {n('queued'):,} queued." + (f" The table has {ions:,} more lines for levulinate at pH 7, which no method here can treat." if ions else ""),
        *([f"- Too large for a binding estimate on this computer (more than {limits()['uma_atoms']:,} atoms): " + ", ".join(f"{b:,} of {'the first ' if k < len(R) else 'all '}{k:,}" for k, b in big) + " ranked frameworks."] if any(b for _, b in big) else []),
        f"- Highest rank with every job finished: {p['highest_rank_complete'] or 'none'}. Highest rank with all three binding estimates: {p['highest_rank_with_binding_estimates'] or 'none'}.", f"- Next: rank {p['next']['rank']}, {p['next']['mof_id']}, {p['next']['task']}." if p["next"] else "- Nothing is left to do.", f"- The queue stopped because {note['stopped_because']}." if note.get("stopped_because") else "- The queue has not been run.",
        *([f"- Machine: {told(note['machine'])}."] if note.get("machine") else []), f"- {no_gcmc()}", f"- {WHY_NOT['levulinate']}", ""]))
