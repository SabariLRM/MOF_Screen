"""Stage 4: which contacts can HMF actually make in this pore?

HMF is placed against each candidate site and the placement is kept only if no
other atom pair is closer than the sum of its Bondi radii. Every result therefore
depends on both the framework and HMF. No energies and no summed score.
The rule is strict: real molecules in tight pores sit a little inside those radii.
A second pass allows small overlaps and shows how much the counts owe to the rule.
"""
from __future__ import annotations
import json, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from . import db, prov
from .framework import RVDW, Framework

RC = RVDW["C"]
STACK_D = 2 * RC                                   # Bondi contact between two carbon planes, 3.40 A
TH = {k: next(x for n, x in v.items() if n.startswith("value")) for k, v in prov.cfg("thresholds").items() if any(n.startswith("value") for n in v)}
CENTROID_MAX = TH["pi_stack_max_centroid"]
NA = 6.02214076e23


def fib(n):
    i = np.arange(n) + 0.5; ph = np.arccos(1 - 2 * i / n); th = np.pi * (1 + 5 ** 0.5) * i
    return np.c_[np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)]


def align(a, b):
    """Rotation taking unit vector a to unit vector b."""
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b)
    v, c = np.cross(a, b), a @ b
    if c < -1 + 1e-9:
        p = np.cross(a, [1, 0, 0]) if abs(a[0]) < 0.9 else np.cross(a, [0, 1, 0])
        return Rotation.from_rotvec(np.pi * p / np.linalg.norm(p)).as_matrix()
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + K + K @ K / (1 + c)


class Guest:
    """HMF in one of its conformers. The hydroxymethyl group rotates; the lowest gas-phase
    conformer folds its hydroxyl onto the ring oxygen and cannot donate outward, so contacts
    through the hydroxyl are tried with every conformer."""
    def __init__(self, k=0):
        g = json.loads((prov.ROOT / "results/target.json").read_text())["output"]
        self.sym = g["geometry"]["symbols"]; self.xyz = np.array(g["conformers"][k]["xyz"])
        self.r = np.array([RVDW[s] for s in self.sym]); m = g["smarts_matches"]
        self.ring = m["furan_ring"][0]; self.cho_c, self.cho_o = m["aldehyde_carbon"][0][:2]
        self.oh_o = m["hydroxyl"][0][1]; self.ring_o = next(i for i in self.ring if self.sym[i] == "O")
        nb = {i: [] for i in range(len(self.sym))}
        for a, b in g["geometry"]["bonds"]: nb[a].append(b); nb[b].append(a)
        self.nb = nb; self.oh_h = next(i for i in nb[self.oh_o] if self.sym[i] == "H")
        self.normal = np.linalg.svd(self.xyz[self.ring] - self.xyz[self.ring].mean(0))[2][2]
    def outward(self, i):
        v = sum(self.xyz[i] - self.xyz[j] for j in self.nb[i]); return v / np.linalg.norm(v)


def conformers():
    n = len(json.loads((prov.ROOT / "results/target.json").read_text())["output"]["conformers"])
    return [Guest(k) for k in range(n)]


class Pore:
    """Clash test of a rigid HMF placement against the periodic framework. overlap: how far two atoms may sink into each other's Bondi radii, A."""
    def __init__(self, f: Framework, guest: Guest, overlap=0.0):
        self.f, self.g, self.overlap = f, guest, overlap
        R = np.linalg.norm(guest.xyz - guest.xyz.mean(0), axis=1).max() * 2 + 4.0
        inv = np.linalg.inv(f.cell); reach = np.ceil(R * np.linalg.norm(inv, axis=0)).astype(int)
        sh = np.array([[a, b, c] for a in range(-reach[0], reach[0] + 1) for b in range(-reach[1], reach[1] + 1)
                       for c in range(-reach[2], reach[2] + 1)]) @ f.cell
        P = (f.pos[None] + sh[:, None]).reshape(-1, 3); idx = np.tile(np.arange(f.n), len(sh))
        fr = P @ inv; pad = R * np.linalg.norm(inv, axis=0)
        k = ((fr > -pad) & (fr < 1 + pad)).all(1)
        self.P, self.idx, self.tree = P[k], idx[k], cKDTree(P[k])
        self.r = np.array([RVDW[s] for s in f.sym])[self.idx]
        self.by_r = [(r, cKDTree(self.P[self.r == r])) for r in np.unique(self.r)]
    def free(self, X, exempt_guest=(), exempt_xyz=None, exempt_r=0.0):
        """Per placement in X (n, 15, 3): True if nothing overlaps.

        Guest atoms in exempt_guest are the bonded atom and its 1-3 neighbours; they are
        not tested against the site and the atoms bonded to it (within exempt_r of it),
        because those distances are set by the contact and always lie inside vdW range.
        """
        n, m = X.shape[:2]; ok = np.ones(n, bool)
        normal = [a for a in range(m) if a not in exempt_guest]
        for a in normal:
            for r, tree in self.by_r:
                k = np.where(ok)[0]
                if not len(k): return ok
                lim = self.g.r[a] + r - self.overlap - 1e-6
                ok[k[np.isfinite(tree.query(X[k, a], distance_upper_bound=lim)[0])]] = False
        k = np.where(ok)[0]
        if len(k) and len(exempt_guest):
            E = X[k][:, list(exempt_guest)]                                       # placements x exempt atoms x 3
            rg = self.g.r[list(exempt_guest)]
            far = np.linalg.norm(E - exempt_xyz, axis=2).max() + rg.max() + self.r.max()
            L = np.array(self.tree.query_ball_point(exempt_xyz, far), int)
            L = L[np.linalg.norm(self.P[L] - exempt_xyz, axis=1) > exempt_r]      # the site and its own neighbours are exempt
            if len(L):
                d = np.linalg.norm(E[:, :, None] - self.P[L][None, None], axis=3)
                ok[k[(d < rg[None, :, None] + self.r[L][None, None] - self.overlap - 1e-6).any((1, 2))]] = False
        return ok


def spins(axis, n):
    """n rotation matrices, evenly spaced about an axis."""
    return Rotation.from_rotvec(np.linspace(0, 2 * np.pi, n, endpoint=False)[:, None] * axis / np.linalg.norm(axis)).as_matrix()


def pi_channel(f, pore, g):
    lat = np.sqrt(CENTROID_MAX ** 2 - STACK_D ** 2); faces, best = 0, None
    base = g.xyz - g.xyz[g.ring].mean(0)
    for ids, X in f.rings:
        c = X.mean(0); n = np.linalg.svd(X - c)[2][2]
        for s in (1, -1):
            u = align(g.normal, s * n); e = np.cross(n, X[0] - c); e /= np.linalg.norm(e); e2 = np.cross(n, e)
            A = spins(n, 12); B = base @ u.T
            both = np.concatenate([np.einsum("nij,kj->nki", A, b) for b in (B, B @ Rotation.from_rotvec(np.pi * e).as_matrix().T)])
            hit = False
            for off in (0.0, lat / 2, lat):                # the smallest offset that fits, tried all round the ring
                t = np.linspace(0, 2 * np.pi, 8, endpoint=False) if off else np.zeros(1)
                o = c + s * STACK_D * n + off * (np.cos(t)[:, None] * e + np.sin(t)[:, None] * e2)
                if pore.free((both[None] + o[:, None, None]).reshape(-1, *base.shape)).any():
                    hit, d = True, float(np.hypot(STACK_D, off))
                    if best is None or off > best["offset_A"]: best = dict(offset_A=float(off), centroid_A=d, interplanar_A=STACK_D)
                    break
            faces += hit
    return faces, best


def contact(pore, g, atom, direction_g, site, direction_f, dists, exempt_r, exempt_atoms, tilts=True):
    """Shortest distance at which guest atom `atom` reaches `site` along direction_f."""
    dirs = [direction_f]
    if tilts:
        p = np.cross(direction_f, [1, 0, 0] if abs(direction_f[0]) < 0.9 else [0, 1, 0]); p /= np.linalg.norm(p)
        t = Rotation.from_rotvec(np.radians(TH["hbond_tilt"]) * p).apply(direction_f)
        dirs += [Rotation.from_rotvec(a * direction_f).apply(t) for a in np.linspace(0, 2 * np.pi, 6, endpoint=False)]
    B0 = g.xyz - g.xyz[atom]
    turn = np.concatenate([spins(v, 12) @ align(direction_g, -v) for v in dirs])
    X = np.einsum("nij,kj->nki", turn, B0) + site
    X = X[None] + np.asarray(dists, float)[:, None, None, None] * np.repeat(dirs, 12, axis=0)[None, :, None]
    ok = pore.free(X.reshape(-1, *B0.shape), exempt_atoms, site, exempt_r).reshape(len(dists), -1).any(1)
    return float(dists[int(np.argmax(ok))]) if ok.any() else None


def any_conformer(pore, gs, atom, direction, *rest):
    """Shortest reach over conformers; atom and direction are functions of the conformer."""
    ds = [d for g in gs if (d := contact(pore, g, atom(g), direction(g), *rest[:4], rest[4](g))) is not None]
    return min(ds) if ds else None


def oh_direction(g):
    v = g.xyz[g.oh_h] - g.xyz[g.oh_o]; return v / np.linalg.norm(v)


def outward(f, i):
    v = -sum((w / np.linalg.norm(w) for _, w in f.nb[i]), np.zeros(3)); n = np.linalg.norm(v)
    return v / n if n > 1e-3 else None


TRIES, ENOUGH = 1_500_000, 40       # as many tries as the packing stage makes for its first molecule; fits wanted for the burial average


def confinement(f, pore, gs):
    """Does HMF fit at all, and how much of its surface is then covered? Random placements of all
    conformers alike until ENOUGH fit or TRIES are spent. In rigid UiO-66 about 5 in a million fit,
    so a short search reports no room where there is some."""
    rng = np.random.default_rng(7); good, tries = [], 0
    while tries < TRIES and len(good) < ENOUGH:
        for g in gs:
            n = 1000 if tries < 3000 else 7000; tries += n
            c = rng.random((n, 3)) @ f.cell; c = c[pore.tree.query(c)[0] > TH["insertion_centre_distance"]]
            if not len(c): continue
            X = np.einsum("nij,kj->nki", Rotation.random(len(c), random_state=int(rng.integers(2 ** 31))).as_matrix(), g.xyz - g.xyz.mean(0)) + c[:, None]
            good.extend(X[pore.free(X)])
    ps, pr, r0 = fib(200), TH["probe_radius"], gs[0].r; area, bury = 4 * np.pi * (r0 + pr) ** 2, []
    own = np.repeat(np.arange(len(r0)), 200)
    for x in (good[i] for i in rng.permutation(len(good))[:ENOUGH]):
        S = (x[:, None] + (r0 + pr)[:, None, None] * ps[None]).reshape(-1, 3)
        ex = (np.linalg.norm(S[:, None] - x[None], axis=2) > r0[None] + pr - 1e-6).all(1); b = np.zeros(ex.sum(), bool)
        for r, tree in pore.by_r: b |= np.isfinite(tree.query(S[ex], distance_upper_bound=r + pr)[0])
        w = (area / 200)[own[ex]]; bury.append(float((w * b).sum() / w.sum()))
    return dict(tries=tries, placements_that_fit=len(good), insertion_fraction=len(good) / tries,
                fraction_below_if_none=None if good else 3 / tries,            # 95 % limit when nothing was found
                mean_buried_surface_fraction=float(np.mean(bury)) if bury else None)


def donors(c) -> int:
    """Framework donors that one of HMF's oxygens reaches, for whichever oxygen reaches most."""
    return max([v["n"] for v in c["hbond_framework_donor"]["reached"].values()] or [0])


def contacts(f, gs, pore) -> dict:
    """Each kind of contact that some placement of HMF makes without a clash."""
    g = gs[0]; mass = float(f.atoms.get_masses().sum()); per_g = lambda n: 1000 * n / mass          # mmol/g of sites
    out = {}
    faces, best = pi_channel(f, pore, g)
    out["pi_stacking"] = dict(rings=len(f.rings), stackable_faces=faces, faces_mmol_g=per_g(faces), best=best)

    rh, ro, rn = RVDW["H"], RVDW["O"], RVDW["N"]
    don = [(int(h), f.nb[h][0][0]) for h in np.where(f.sym == "H")[0] if f.nb[h] and f.sym[f.nb[h][0][0]] in "ON"]
    d_scan = np.arange(TH["hbond_scan_start"], rh + ro + 1e-9, 0.2); hits = {}
    for h, o in don:
        v = f.nb[h][0][1]; v = -v / np.linalg.norm(v)
        for nm, a in (("aldehyde_O", g.cho_o), ("ring_O", g.ring_o), ("hydroxyl_O", g.oh_o)):
            d = any_conformer(pore, gs, lambda q: a, lambda q: q.outward(a), f.pos[h], v, d_scan, TH["donor_exempt_radius"], lambda q: (a, *q.nb[a]))
            if d: hits.setdefault(nm, []).append(d)
    out["hbond_framework_donor"] = dict(donors=len(don), donor_mmol_g=per_g(len(don)),
        reached={k: dict(n=len(x), shortest_H_O_A=min(x)) for k, x in hits.items()})

    acc = [i for i in range(f.n) if (f.sym[i] == "O" and len(f.nb[i]) <= 2) or (f.sym[i] == "N" and len(f.nb[i]) == 2)]
    ha = []
    for i in acc:
        v = outward(f, i)
        if v is None: continue
        top = rh + (ro if f.sym[i] == "O" else rn) + 1e-9
        d = any_conformer(pore, gs, lambda q: q.oh_h, oh_direction, f.pos[i], v, np.arange(TH["hbond_scan_start"], top, 0.2),
                          max(np.linalg.norm(w) for _, w in f.nb[i]) + 0.1, lambda q: (q.oh_h, q.oh_o))
        if d: ha.append(d)
    out["hbond_framework_acceptor"] = dict(acceptors=len(acc), reached=len(ha), shortest_H_A_A=min(ha) if ha else None)

    am = {"primary": [], "secondary": [], "tertiary": []}
    inring = {i for ids, _ in f.rings for i in ids}
    for i in np.where(f.sym == "N")[0]:
        nc, nh = f.count(i, "C"), f.count(i, "H")
        if i in inring or nc + nh != 3 or nc == 0: continue
        amide = any(f.sym[k] == "O" and len(f.nbs(k)) == 1 for j, _ in f.nbs(i) if f.sym[j] == "C" for k, _ in f.nbs(j))
        if not amide: am[{2: "primary", 1: "secondary", 0: "tertiary"}[nh]].append(int(i))
    out["amine"] = {}
    for k, L in am.items():
        n = 0
        for i in L:
            w = [x / np.linalg.norm(x) for _, x in f.nb[i]]; nrm = np.cross(w[0] - w[1], w[0] - w[2])
            nrm /= np.linalg.norm(nrm)
            n += any(contact(pore, g, g.cho_c, s * np.cross(g.xyz[g.cho_o] - g.xyz[g.cho_c], g.xyz[g.ring[0]] - g.xyz[g.cho_c]) /
                     np.linalg.norm(np.cross(g.xyz[g.cho_o] - g.xyz[g.cho_c], g.xyz[g.ring[0]] - g.xyz[g.cho_c])),
                     f.pos[i], q * nrm, [RC + rn], TH["amine_exempt_radius"], (g.cho_c,)) for s in (1, -1) for q in (1, -1))
        out["amine"][k] = dict(n=len(L), aldehyde_carbon_reaches=n)

    from ase.data import atomic_numbers, covalent_radii
    oms, D = dict(metals=int(f.metal.sum()), aldehyde_O=0, hydroxyl_O=0), fib(120)
    for m in np.where(f.metal)[0]:
        w = np.array([x for _, x in f.nb[m]])
        if len(w) < 2: continue
        gap = np.linalg.norm(w[:, None] - w[None], axis=2); gap = gap[np.triu_indices(len(w), 1)]
        don_gap = np.median(np.sort(gap)[:len(w)])           # spacing this metal already gives its own donors
        L = covalent_radii[atomic_numbers[f.sym[m]]] + covalent_radii[8]
        cand = D[(np.linalg.norm(L * D[:, None] - w[None], axis=2) >= don_gap).all(1)]
        if not len(cand): continue
        v = cand.mean(0); v = v / np.linalg.norm(v) if np.linalg.norm(v) > 0.2 else cand[0]
        for nm, a in (("aldehyde_O", g.cho_o), ("hydroxyl_O", g.oh_o)):
            oms[nm] += any_conformer(pore, gs, lambda q: a, lambda q: q.outward(a), f.pos[m], v, [L],
                                     np.linalg.norm(w, axis=1).max() + 0.1, lambda q: (a, *q.nb[a])) is not None
    out["open_metal"] = oms
    out["any_specific_contact"] = bool(faces or hits or ha or oms["aldehyde_O"] or oms["hydroxyl_O"] or any(v["aldehyde_carbon_reaches"] for v in out["amine"].values()))
    return out


def one(cid, second=True):
    try:
        gs = conformers(); f = Framework(prov.ROOT / db.cif(cid)); pore = Pore(f, gs[0], TH["contact_overlap"]); out = contacts(f, gs, pore)
        out["confinement"] = confinement(f, pore, gs); fits = out["confinement"]["placements_that_fit"]
        out["any_channel"] = bool(out["any_specific_contact"] or fits)      # confinement is a channel in its own right
        if second:
            soft = Pore(f, gs[0], TH["contact_overlap_soft"]); c = contacts(f, gs, soft); out["overlap_allowed"] = dict(stackable_faces=c["pi_stacking"]["stackable_faces"], faces_mmol_g=c["pi_stacking"]["faces_mmol_g"], donors=donors(c), acceptors=c["hbond_framework_acceptor"]["reached"], any_specific_contact=c["any_specific_contact"])
            if fits < ENOUGH: c = confinement(f, soft, gs); out["overlap_allowed"].update(placements_that_fit=c["placements_that_fit"], tries=c["tries"])
        return cid, out
    except Exception as e:
        return cid, dict(error=repr(e)[:200])


def summary(res):
    ok = [r for r in res.values() if "error" not in r]
    return dict(placed=len(ok), errors=len(res) - len(ok), no_channel=sum(not r["any_channel"] for r in ok), no_specific_contact=sum(not r["any_specific_contact"] for r in ok),
                no_specific_contact_if_overlap=sum(not r["overlap_allowed"]["any_specific_contact"] for r in ok), no_room=sum(not r["confinement"]["placements_that_fit"] for r in ok), no_room_if_overlap=sum(r["overlap_allowed"].get("placements_that_fit") == 0 for r in ok))


def sensitivity(ids):
    """Do the yes/no contacts depend on the search settings? Each is moved while the rest stay put."""
    global TH
    base, keep = {i: one(i, False)[1] for i in ids}, dict(TH); rows = []
    flags = lambda r: dict(pi=r["pi_stacking"]["stackable_faces"] > 0, donor=bool(r["hbond_framework_donor"]["reached"]), acceptor=r["hbond_framework_acceptor"]["reached"] > 0,
                           metal=r["open_metal"]["aldehyde_O"] + r["open_metal"]["hydroxyl_O"] > 0, any=r["any_channel"])
    for k, v in (("hbond_scan_start", 1.4), ("hbond_scan_start", 1.8), ("hbond_tilt", 20), ("hbond_tilt", 40), ("insertion_centre_distance", 1.5)):
        TH = dict(keep, **{k: v}); new = {i: one(i, False)[1] for i in ids}
        rows.append(dict(setting=k, value=v, frameworks=len(ids), changed={i: [f for f in flags(base[i]) if flags(base[i])[f] != flags(new[i])[f]] for i in ids if flags(base[i]) != flags(new[i])}))
    TH = keep
    return rows


def main(args):
    h = prov.hashes(["results/target.json", "results/geometry.json", "results/sanity.json", "src/hmfscreen/channels.py", "src/hmfscreen/framework.py", *(f"config/thresholds.yaml#{k}" for k in ("pi_stack_max_centroid", "hbond_scan_start", "hbond_tilt", "donor_exempt_radius", "amine_exempt_radius", "insertion_centre_distance", "probe_radius", "contact_overlap", "contact_overlap_soft"))])
    prov.load("results/target.json"); geo, san = (prov.load(f"results/{k}.json")["frameworks"] for k in ("geometry", "sanity"))
    ids = sorted((i for i in geo if geo[i]["verdict"] != "rejected" and san[i]["verdict"] == "pass"), key=lambda i: -db.table().loc[i, "natoms"])
    if args[:1] == ["sensitivity"]:
        small = [i for i in ids if db.table().loc[i, "natoms"] < 400]; pick = list(np.random.default_rng(11).choice(small, 21, replace=False))
        with prov.exclusive("channels sensitivity"), ProcessPoolExecutor(7) as ex: parts = list(ex.map(sensitivity, [pick[k::7] for k in range(7)]))
        rows = [dict(p[0], frameworks=len(pick), changed={k: v for q in p for k, v in q["changed"].items()}) for p in zip(*parts)]
        prov.write_record(prov.ROOT / "results/channels_sensitivity.json", stage="s4_channels", command="bin/run.py channels sensitivity", tool="hmfscreen.channels", tool_version=prov.sha256(__file__)[:12], inputs=h, output=dict(rows=rows))
        print(*rows, sep="\n"); return
    with prov.exclusive("channels"), ProcessPoolExecutor(7) as ex:
        res = {}
        for n, (i, r) in enumerate(ex.map(one, ids), 1):
            res[i] = r
            if n % 100 == 0: print(n, "of", len(ids), file=sys.stderr, flush=True)
    prov.write_record(prov.ROOT / "results/channels.json", stage="s4_channels", command="bin/run.py channels",
        tool="hmfscreen.channels", tool_version=prov.sha256(__file__)[:12], inputs=h, output=dict(summary=summary(res), frameworks=res))
    print(summary(res))
