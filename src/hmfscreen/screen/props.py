"""What is reported about a framework that passed, and what orders it. None of these can reject anything.

Contacts, packed room and water's Henry coefficient are the original pipeline's own calculations on the cleaned structure.
New here: how HMF's chance of fitting compares with levulinic acid's, how much of HMF the framework touches, and the
electrostatic potential HMF meets. The framework is rigid and dry throughout.
"""
from __future__ import annotations
import contextlib, functools, json, math, re, subprocess, tempfile, time
from pathlib import Path
import numpy as np
from ase.data import atomic_masses
from scipy.spatial import cKDTree
from .. import channels, db, guests, henry, packing, prov, raspa, widom
from ..channels import TH, fib
from ..framework import RVDW
from . import insert, pores, store, warn
from .settings import cfg

T = henry.T
PACMAN = prov.ROOT / "opt/venv-pacman/bin/python"; EQEQ = prov.ROOT / "opt/venv-mofchecker/bin/python"
ELEMENTARY = 8.617333262e-5          # eV per K: turns the kernel's K per elementary charge into volts
WANT, MOST = 300, 200_000            # fits wanted and attempts per shape in the comparison with levulinic acid


UFF = prov.ROOT / "data/forcefield/uff.txt"


@functools.lru_cache
def lj() -> dict:
    """The original pipeline's framework parameters, and UFF's own (10.1021/ja00051a040) for the elements its table leaves out: the
    lanthanides, the alkaline earths, iodine and others. For every metal in both tables the two agree, so this adds elements and changes none."""
    out = raspa.framework_lj()
    for l in UFF.read_text().splitlines():
        w = l.split("\t"); s = re.match(r"[A-Z][a-z]?", w[0])
        if s and len(w) == 12: out.setdefault({"Lw": "Lr"}.get(s[0], s[0]), (float(w[4]) / raspa.KB, float(w[3]) * 2 ** (-1 / 6)))
    return out


@contextlib.contextmanager
def every_element():
    """widom.Host looks its parameters up in raspa.framework_lj(); inside this block it finds the larger table."""
    old = raspa.framework_lj; table = lj(); raspa.framework_lj = lambda: table
    try: yield
    finally: raspa.framework_lj = old


def extend() -> None:
    """The same for the whole life of a worker process."""
    table = lj(); raspa.framework_lj = lambda: table


def geometry(text) -> dict:
    """Zeo++ at the accuracy of the original pipeline: diameters, and the surface and volume that nitrogen's probe reaches."""
    r, n = cfg()["probe_nitrogen_A"], cfg()["zeo_samples"]; out, hidden = pores.careful(text, ["-ha"], ["-resex", "out.res"], ["-sa", r, r, n["surface_per_atom"], "out.sa"], ["-vol", r, r, n["volume"], "out.vol"]); v = {}
    for k in ("sa", "vol"):
        w = out[k].split("\n")[0].split(); v.update({a.rstrip(":"): float(b) for a, b in zip(w, w[1:]) if a.endswith(":")})
    a = pores.load(text).atoms; m = float(a.get_masses().sum()); k = 1 + atomic_masses[1] / m if hidden else 1.0          # takes the hidden atom's mass out again
    return dict(pores.named(out), hidden_hydrogen=hidden, density_g_cm3=v["Density"] / k, surface_m2_g=v["ASA_m^2/g"] * k, surface_m2_cm3=v["ASA_m^2/cm^3"], volume_cm3_g=v["AV_cm^3/g"] * k, void_fraction=v["AV_Volume_fraction"], closed_surface_m2_g=v["NASA_m^2/g"] * k, closed_volume_cm3_g=v["NAV_cm^3/g"] * k, probe_A=r)


def contacts(text) -> dict:
    """The original pipeline's contact counts: strict, and with a small overlap allowed."""
    f = pores.load(text); gs = channels.conformers(); mass = float(f.atoms.get_masses().sum()); out = {}
    for name, allow in (("strict", TH["contact_overlap"]), ("soft", TH["contact_overlap_soft"])):
        c = channels.contacts(f, gs, channels.Pore(f, gs[0], allow)); d, a = channels.donors(c), c["hbond_framework_acceptor"]["reached"]; o = c["open_metal"]
        out[name] = dict(faces=c["pi_stacking"]["stackable_faces"], faces_mmol_g=c["pi_stacking"]["faces_mmol_g"], donors=d, acceptors=a, donors_mmol_g=1000 * d / mass, acceptors_mmol_g=1000 * a / mass, metal_reached=o["aldehyde_O"] + o["hydroxyl_O"], any=c["any_specific_contact"])
    return dict(out, rings=len(f.rings), acid_groups=warn.acid_groups(f), amines={k: v["n"] for k, v in c["amine"].items() if v["n"]})


def room(text) -> dict:
    """Most HMF that random packing got in, over five starts."""
    f = pores.load(text); G, r = packing.hmf(); runs = [packing.pack(f, G, r, s + 1) for s in range(packing.SEEDS)]; m = int(np.prod(runs[0][2])); n = [a for a, _, _ in runs]; unit = 126.11 * 1000 / f.atoms.get_masses().sum()
    return dict(packed_mg_g=max(n) / m * unit, spread_mg_g=(max(n) - min(n)) / m * unit, molecules_per_cell=max(n) / m, supercell=runs[0][2].tolist())


def shapes(name) -> tuple:
    """Three low-energy shapes of a molecule and its atoms' radii."""
    m = [guests.model(name, k) for k in range(3)]; return [np.array(x["xyz"], float) for x in m], [RVDW[s] for s in m[0]["symbols"]]


def covered(f, X, r) -> dict:
    """The share of a molecule's surface that the framework covers, what covers it, and how close the atoms come, over placements X. The rule is that
    of channels.confinement(): a point of the probe-accessible surface is covered if a framework atom keeps the probe away from it."""
    ps, pr, r = fib(200), TH["probe_radius"], np.array(r); R = np.linalg.norm(X - X.mean(1, keepdims=True), axis=2).max() + r.max() + 2 * pr + 2.5
    P, idx, _, _ = widom.images(f.cell, f.atoms.get_scaled_positions(wrap=True), R); rf = np.array([RVDW[s] for s in f.sym])[idx]; inv = np.linalg.inv(f.cell)
    hc = np.array([s == "H" and all(f.sym[j] == "C" for j, _ in f.nb[i]) for i, s in enumerate(f.sym)]); plain = ((f.sym == "C") | hc)[idx]; ring = np.isin(np.arange(f.n), [i for ids, _ in f.rings for i in ids])[idx]; tree, share, bare, arom, gap = cKDTree(P), [], [], [], []
    for x in X:
        x = x - np.floor(x.mean(0) @ inv) @ f.cell; near = np.array(tree.query_ball_point(x.mean(0), R), int)
        if not len(near): share.append(0.0); continue                 # in the middle of a wide pore nothing is within reach
        Q, q = P[near], rf[near]
        S = (x[:, None] + (r + pr)[:, None, None] * ps[None]).reshape(-1, 3); own = np.repeat(np.arange(len(r)), len(ps)); out = (np.linalg.norm(S[:, None] - x[None], axis=2) > r[None] + pr - 1e-6).all(1); w = ((r + pr) ** 2)[own[out]]
        d = np.linalg.norm(S[out][:, None] - Q[None], axis=2) - q[None] - pr; k = d.argmin(1); hit = d.min(1) < 0; share.append((w * hit).sum() / w.sum())
        if hit.any(): bare.append((w * hit * plain[near][k]).sum() / (w * hit).sum()); arom.append((w * hit * ring[near][k]).sum() / (w * hit).sum())
        gap += (np.linalg.norm(x[:, None] - Q[None], axis=2) - r[:, None] - q[None]).min(1).tolist()
    pc = lambda v: float(np.mean(v)) * 100 if v else None; g = np.percentile(gap, [10, 50, 90]) if gap else [math.nan] * 3; return dict(contact_percent=pc(share), contact_percent_best=float(np.max(share)) * 100, hydrocarbon_percent_of_contact=pc(bare), aromatic_percent_of_contact=pc(arom), gap_10_50_90_percent_A=[float(v) for v in g] if gap else None, placements=len(X))


def acid(text) -> dict:
    """The same random placements for HMF and levulinic acid: how often each fits and how much of each the framework touches. Shape only; it says nothing about attraction."""
    f = pores.load(text); G = {n: shapes(n) for n in ("HMF", "levulinic_acid")}
    for allow in (TH["contact_overlap"], TH["contact_overlap_soft"]):          # radii as they are; the small overlap, for both molecules, only if one of them never fits
        got = {n: pores.search(f, allow, g, WANT, MOST, 2000, 3) for n, g in G.items()}
        if all(len(x[0]) for x in got.values()): break
    out = {n: dict(fits=len(X), attempts=int(tried.sum()), overlap_allowed_A=allow, surface=covered(f, X[:40], G[n][1]) if len(X) else None) for n, (X, _, tried) in got.items()}
    h, l = out["HMF"], out["levulinic_acid"]
    if h["fits"] and l["fits"]: r = (h["fits"] / h["attempts"]) / (l["fits"] / l["attempts"]); out.update(fit_ratio=r, fit_ratio_error=r * math.sqrt(1 / h["fits"] + 1 / l["fits"]))
    return out


def water(job) -> dict:
    """Water's Henry coefficient with given charges, by the original pipeline's sums and with its random numbers, and the potential HMF's atoms meet in the same field."""
    text, q, potential = job; f = pores.load(text); w = raspa.spce()
    with every_element(): host = insert.Host(f, q)
    r = widom.widom(host, w, T, henry.SHORT, 1)
    if not henry.settled(r): r = widom.widom(host, w, T, henry.LONG, 1)
    r["converged"] = henry.settled(r); r["dry"] = -math.log10(r["henry_mol_kg_Pa"]) if r["henry_mol_kg_Pa"] > 0 else None; r["dry_error"] = r["henry_err"] / r["henry_mol_kg_Pa"] / math.log(10) if r["henry_mol_kg_Pa"] > 0 else None
    if potential:
        G = shapes("HMF"); X = next((X for a in (TH["contact_overlap"], TH["contact_overlap_soft"]) if len(X := pores.search(f, a, G, 200, MOST, 2000, 4)[0])), None)
        if X is not None:
            p = X.reshape(-1, 3); u = host.energy(dict(xyz=[[0, 0, 0]], charges=[1.0], lj=[(0.0, 1.0)]), p, np.tile(np.eye(3), (len(p), 1, 1))) * ELEMENTARY; u = u[np.isfinite(u)]
            r["potential_V"] = dict(mean=float(u.mean()), sd=float(u.std()), lowest=float(u.min()), highest=float(u.max()), points=len(u))
    return r


def charge(tool, texts, seconds=900) -> list:
    """Charges for several CIFs from PACMAN or EQeq, which run in environments of their own: [{q, tool} or {not_assessed}]. A structure that
    takes longer than `seconds` or takes the program down is given up, and the program is started again for the rest."""
    py, script = (PACMAN, "bin/pacman_run.py") if tool == "pacman" else (EQEQ, "bin/eqeq_run.py"); out, todo = [None] * len(texts), list(range(len(texts)))
    with tempfile.TemporaryDirectory() as d:
        for i, t in enumerate(texts): Path(d, f"s{i}.cif").write_text(t)
        while todo:
            with open(Path(d, "err"), "w+") as err, subprocess.Popen([str(py), str(prov.ROOT / script), *([str(cfg()["pacman_seed"])] if tool == "pacman" else []), *(str(Path(d, f"s{i}.cif")) for i in todo)], stdout=subprocess.PIPE, stderr=err, text=True) as run:
                while todo:
                    t0 = time.time()
                    try:
                        with store.limit(seconds):
                            while (l := run.stdout.readline()) and not l.startswith("{"): pass
                    except store.TookTooLong: run.kill(); out[todo.pop(0)] = dict(not_assessed=f"stopped after {seconds:g} s"); break
                    if not l: err.seek(0); out[todo.pop(0)] = dict(not_assessed=f"the program stopped: {err.read().strip()[-200:] or 'no message'}"); break
                    x = json.loads(l); i = todo.pop(0); q = x.get("q"); n = texts[i].count("\n") - texts[i][:texts[i].rindex("_atom_site_")].count("\n") - 1
                    out[i] = dict(q=[round(v, 5) for v in q], tool=x["tool"], seconds=round(time.time() - t0, 2)) if q and len(q) == n and np.isfinite(q).all() else dict(not_assessed=x.get("error") or "no charge for every atom", seconds=round(time.time() - t0, 2))
    return out
