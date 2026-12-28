"""Checks D, E and F: is the opening wide enough, does a channel run through the crystal, and does HMF fit? Rigid framework, no energies."""
from __future__ import annotations
import ctypes, functools, json, re, subprocess, tempfile
from pathlib import Path
import numpy as np
from ase import Atoms
from .. import db, framework, packing, prov, widom
from ..channels import TH
from ..framework import RVDW
from .clean import Graph
from .settings import cfg, limit

SRC = Path(__file__).with_name("place.c")
ZEO = prov.ROOT / "opt/zeo++-0.3/network-O2"          # the original pipeline's Zeo++ 0.3, compiled with optimisation (bin/build_zeopp.sh); its output is the same
RES = ("largest_cavity_A", "limiting_A", "cavity_on_path_A", "along_a_A", "along_b_A", "along_c_A")          # what -resex writes, in this order


def load(text) -> Graph:
    """The bond graph of a stored CIF."""
    with tempfile.NamedTemporaryFile("w", suffix=".cif") as t: t.write(text); t.flush(); return Graph(framework.read_p1(t.name))


@functools.lru_cache
def hmf() -> dict:
    """HMF as the original pipeline computed it from PubChem's structure: conformers, radii, narrowest width of each conformer."""
    t = prov.load("results/target.json"); e = t["envelope_over_conformers"]; w = e["min_vdw_width_A"]; return dict(width=float(w[0]), widest_conformer=float(w[1]), circle=e.get("min_projection_diameter_A"))


def width() -> float: return hmf()["width"]


class ZeoFailed(RuntimeError): pass


def zeo(text, *options, seconds=None) -> dict:
    """Run Zeo++ on a CIF. options: lists of arguments, each ending in the name of the file it writes. Returns those files."""
    with tempfile.TemporaryDirectory() as d:
        Path(d, "s.cif").write_text(text); names = [o[-1] for o in options if o[-1].startswith("out.")]
        r = subprocess.run([str(ZEO), *(str(x) for o in options for x in o), "s.cif"], cwd=d, capture_output=True, text=True, timeout=seconds or limit("time_limit")["zeo_s"]); out = {n[4:]: Path(d, n).read_text() if Path(d, n).exists() else "" for n in names}
        if r.returncode or not all(out.values()): raise ZeoFailed(f"Zeo++ ended with code {r.returncode}: {(r.stdout + r.stderr).strip().splitlines()[-1][:120] if (r.stdout + r.stderr).strip() else 'no output'}")
        return out


def hide(text) -> str:
    """The same crystal with one hydrogen hidden inside its largest carbon or metal atom. Zeo++'s -ha rebuilds every atom from spheres as large as
    the smallest atom. Without hydrogens these spheres nearly coincide and its volume check stops the program. The hidden atom is covered on all sides, so the pores stay as they are."""
    a = load(text).atoms; k = int(np.argmax([RVDW[s] for s in a.get_chemical_symbols()])); a.info.clear(); return db.cif_text(a + Atoms("H", positions=[a.positions[k] + (0.2, 0.0, 0.0)]))


def careful(text, *options) -> tuple:
    """zeo(), repeated with a hidden hydrogen if it stops on a crystal without any. Returns its files and whether that was needed."""
    try: return zeo(text, *options), False
    except ZeoFailed:
        if " H " in text: raise
        return zeo(hide(text), *options), True


def named(files) -> dict: return dict(zip(RES, (float(x) for x in files["res"].split()[1:7])))


def diameters(text, level="full") -> dict:
    """level: a named accuracy of Zeo++'s -ha, or 'full' for its default."""
    r, hidden = careful(text, ["-ha"] if level == "full" else ["-ha", level], ["-resex", "out.res"]); return dict(named(r), hidden_hydrogen=True) if hidden else named(r)


def settle(d, slack_down, slack_up) -> str | None:
    """The verdict on a limiting diameter known to lie between d - slack_down and d + slack_up, or None if a limit falls inside that range."""
    w = width(); lo = w - limit("pore_review_margin")["value_A"]; side = lambda x: "pass" if x >= w else "review" if x >= lo else "fail"
    a, b = side(d - slack_down), side(d + slack_up); return a if a == b else None


def opening(text) -> dict:
    """Checks D and E for one structure, with no more Zeo++ accuracy than the verdict needs."""
    q = diameters(text, "S4")
    if v := settle(q["limiting_A"], limit("zeo_shortcuts")["coarse_A"], 0.0): return dict(q, accuracy="S4", verdict=v)
    q = diameters(text); return dict(q, accuracy="full", verdict=settle(q["limiting_A"], 0.0, 0.0))


def directions(z) -> list:
    """Crystal axes along which an HMF-sized sphere passes from cell to cell."""
    return [x for x in "abc" if z[f"along_{x}_A"] >= width()]


def network(z) -> str:
    """What kind of pore the largest cavity belongs to."""
    if z["limiting_A"] >= width(): return "continuous channel"
    if z["largest_cavity_A"] < width(): return "no cavity as wide as HMF"
    return "cavity behind an opening narrower than HMF" if z["limiting_A"] > 0 else "closed cavity"


def search(f, allow, guest, want, most, batch, seed) -> tuple:
    """Random placements of a rigid guest until `want` of them fit: coordinates and conformer of each, and the attempts made per conformer."""
    G, r = guest; g = np.ascontiguousarray(np.array([np.asarray(x) - np.mean(x, 0) for x in G])); rg = np.array(r, float); rf = np.array([RVDW[s] for s in f.sym]); h = np.array(f.cell, float); w = max(rf.max() + rg.max() - allow, 2.5)
    x, i, lo, top = widom.images(h, f.atoms.get_scaled_positions(wrap=True), w); nb, start, o = widom.bins(x, lo, top, w); D, I, c = widom.D, widom.I, ctypes; tried = np.zeros(len(g), np.int64); at = np.zeros((want, 12)); which = np.zeros(want, np.int32)
    fn = widom.compiled(SRC).place; fn.restype = c.c_int; fn.argtypes = [c.c_int, c.c_int, D, D, D, D, I, D, c.c_double, I, D, D, c.c_double, c.c_uint64, c.c_long, c.c_long, c.c_int, np.ctypeslib.ndpointer(np.int64, flags="C"), I, D]
    n = fn(g.shape[1], len(g), g, rg, h, np.ascontiguousarray(np.linalg.inv(h)), nb, lo, w, start, np.ascontiguousarray(x[o]), rf[i][o], allow, seed, most, batch, want, tried, which, at)
    return np.einsum("nij,nkj->nki", at[:n, 3:].reshape(-1, 3, 3), g[which[:n]]) + (at[:n, :3] @ h)[:, None], which[:n], tried


def place(f, allow, seed=1, most=None, guest=None) -> dict:
    """One placement of HMF that overlaps nothing, or the attempts it took not to find one. allow: how far two atoms may sink into each other's van der Waals radii."""
    p = limit("placement"); X, k, tried = search(f, allow, guest or packing.hmf(), 1, most or p["most"], p["batch"], seed); ok = len(X) > 0
    out = dict(fits=ok, attempts=int(tried.sum()), attempts_per_conformer=tried.tolist(), seed=seed, overlap_allowed_A=allow, stopped="first valid placement" if ok else "search budget used up")
    if ok: out.update(conformer=int(k[0]), xyz=np.round(X[0], 3).tolist())
    return out


def fit(text) -> dict:
    """Check F. A small overlap is allowed, because real contacts sink a little into the van der Waals radii; the strict answer is recorded beside it."""
    f = load(text); soft = place(f, TH["contact_overlap_soft"]); strict = place(f, TH["contact_overlap"], most=limit("placement")["first"]) if soft["fits"] else None
    return dict(soft, fits_without_overlap=strict and strict["fits"], strict_attempts=strict and strict["attempts"])
