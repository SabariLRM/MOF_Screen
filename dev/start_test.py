"""How much does a binding estimate depend on where the molecule starts? The queue relaxes only the best of twenty places. Here the five best are relaxed, for four frameworks and the two molecules that compete.
They are the two where HMF leads (437-MOF) and trails (ERARUM) levulinic acid by most, among those with fewer than 500 atoms and no bond to a metal or shared proton, and two small ones of the first fifteen.
Expected before the first run: the lowest of the five lies less than 5.7 kJ/mol, the limit that UMA is held to, below the estimate of the queue.

python dev/start_test.py            about 55 minutes; goes on where it stopped
python dev/start_test.py swap       about 15 minutes, after the other one

The second asks whether the largest differences between the two molecules are real. In 437-MOF HMF hangs on the framework by the hydrogen bond of its alcohol group, and none of the places tried for levulinic acid
has one. In ERARUM it is the other way round. So the weaker molecule is started from the stronger one's hydrogen bond. Expected before the first run: an acid gives its hydrogen at least as readily as an alcohol, so
in 437-MOF levulinic acid gains most of the 27 to 36 kJ/mol that it trails by; in ERARUM HMF gains part of its 29.

Results. Five places instead of one: six of the eight energies fell by 3 kJ/mol at most, two by 8 (HMF in 437-MOF and in ERARUM), so the first expectation failed. Swapped: levulinic acid gained 20 kJ/mol in 437-MOF
and HMF 29 in ERARUM, where nothing is left of the difference. The twenty places of the classical model miss hydrogen bonds, and what the queue finds between the two molecules says nothing about selectivity.
"""
import json, sys, tempfile, time; from concurrent.futures import ProcessPoolExecutor; from pathlib import Path; import numpy as np; from scipy.spatial.transform import Rotation
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from hmfscreen import db, ml, prov, sampling
from hmfscreen.screen import heavy, pores, props, store
OUT = Path(__file__).with_name("start_test.json"); WHICH = {"Sc66943f59217886": "437-MOF", "S0d15c4153b0bcac": "ERARUM", "Sea43c31b7651972": "MIL-53(Al)-FA", "S0ea0421c396cd09": "HAFTOZ"}


def five(st, i, guest, most=5) -> dict:
    """The same steps as heavy.bind, with the same random numbers, but the best few places are relaxed."""
    f = pores.load(st.cif(i)); a, q = heavy.box(f, np.array(st.get("pacman", i)["q"])); a, n, L = heavy.normal(a), len(a), heavy.limits()
    with tempfile.TemporaryDirectory(prefix="bind_") as d, props.every_element(), ProcessPoolExecutor(8, initializer=props.extend) as ex:
        p = Path(d, "host.cif"); p.write_text(db.cif_text(a, q, "host")); G = heavy.start(ex, str(p), guest)
    sym = [*a.get_chemical_symbols(), *ml.shapes(guest)[0]["symbols"]]; g = ml.is_guest(n, len(sym) - n); X = [np.vstack([a.positions, x]) for _, x, _ in G]; first = {k: next(j for j, t in enumerate(G) if t[2] == k) for k in {t[2] for t in G}}; at = sorted(first.values())
    z = heavy.uma(sym, a.cell, X, guest=g, apart_at=np.array(at)); zero = {G[j][2]: z["apart"][k] for k, j in enumerate(at)}; e = np.array([z["energy"][j] - zero[t[2]] for j, t in enumerate(G)]); E = []
    for j in np.argsort(e)[:most]: r = heavy.uma(sym, a.cell, [X[j]], relax=g, guest=g, fmax=L["force_eV_A"], steps=L["steps"]); E.append(dict(before=float(e[j]), after=float(r["energy"][0] - r["apart"][0]), largest_force_eV_A=float(r["fmax_eV_A"][0])))
    return dict(queue=st.get(f"bind_{guest}", i)["energy_kJ_mol"], relaxed=E, lowest=min(x["after"] for x in E), lower_by=st.get(f"bind_{guest}", i)["energy_kJ_mol"] - min(x["after"] for x in E))


def donor(symbols, x) -> tuple:
    """The oxygen that carries a hydrogen, and that hydrogen. Both molecules have one such pair."""
    s = np.array(symbols); O, H = np.flatnonzero(s == "O"), np.flatnonzero(s == "H"); d = np.linalg.norm(x[O][:, None] - x[H][None], axis=2); j, k = np.unravel_index(d.argmin(), d.shape); return int(O[j]), int(H[k])


def swap(st, i, sitting, guest, n_try=40_000, most=3) -> dict:
    """The guest started with its O-H where the sitting molecule has its own, turned at random about that place. The twenty best by the classical model go to UMA, and the best few of those are relaxed."""
    f = pores.load(st.cif(i)); a, q = heavy.box(f, np.array(st.get("pacman", i)["q"])); a, n, L, rng = heavy.normal(a), len(a), heavy.limits(), np.random.default_rng(1); b = st.get(f"bind_{sitting}", i); s = b["symbols"][n:]; x0 = np.array(b["xyz"])[n:]
    o, h = donor(s, x0); at, along = x0[o], (x0[h] - x0[o]) / np.linalg.norm(x0[h] - x0[o]); G = []
    with tempfile.TemporaryDirectory(prefix="bind_") as d, props.every_element():
        p = Path(d, "host.cif"); p.write_text(db.cif_text(a, q, "host")); host = sampling.host(str(p))
        for k, m in enumerate(ml.shapes(guest)[:3]):
            x = np.array(m["xyz"], float); x = x - x.mean(0); o, h = donor(m["symbols"], x); u = (x[h] - x[o]) / np.linalg.norm(x[h] - x[o]); aim = along + 0.35 * rng.normal(size=(n_try, 3)); aim /= np.linalg.norm(aim, axis=1)[:, None]
            first = Rotation.align_vectors(along[None], u[None])[0]; axis = np.cross(along, aim); sine = np.linalg.norm(axis, axis=1); tilt = Rotation.from_rotvec(axis / np.maximum(sine, 1e-9)[:, None] * np.arctan2(sine, aim @ along)[:, None]); Q = (Rotation.from_rotvec(aim * rng.uniform(0, 2 * np.pi, n_try)[:, None]) * tilt * first).as_matrix()
            P = at + 0.15 * rng.normal(size=(n_try, 3)) - np.einsum("nij,j->ni", Q, x[o]); e = host.energy(m, P, Q) * ml.R / 1000
            for j in np.argsort(e)[:400]: G.append((float(e[j]), P[j] + x @ Q[j].T, k))
    G.sort(key=lambda t: t[0]); keep = []
    for t in G:
        if np.isfinite(t[0]) and all(np.sqrt(((t[1] - v[1]) ** 2).sum(1).mean()) > 0.7 for v in keep): keep.append(t)
        if len(keep) == 20: break
    sym = [*a.get_chemical_symbols(), *ml.shapes(guest)[0]["symbols"]]; g = ml.is_guest(n, len(sym) - n); X = [np.vstack([a.positions, x]) for _, x, _ in keep]; first = {k: next(j for j, t in enumerate(keep) if t[2] == k) for k in {t[2] for t in keep}}; ap = sorted(first.values())
    z = heavy.uma(sym, a.cell, X, guest=g, apart_at=np.array(ap)); zero = {keep[j][2]: z["apart"][k] for k, j in enumerate(ap)}; e = np.array([z["energy"][j] - zero[t[2]] for j, t in enumerate(keep)]); E = []; inv = np.linalg.inv(np.array(a.cell)); O = np.array(a.get_chemical_symbols()) == "O"
    for j in np.argsort(e)[:most]:
        r = heavy.uma(sym, a.cell, [X[j]], relax=g, guest=g, fmax=L["force_eV_A"], steps=L["steps"]); y = r["positions"][0][g]; h = donor(sym[n:], y)[1]; v = a.positions[O] - y[h]; v -= np.rint(v @ inv) @ np.array(a.cell)
        E.append(dict(classical=keep[j][0], before=float(e[j]), after=float(r["energy"][0] - r["apart"][0]), largest_force_eV_A=float(r["fmax_eV_A"][0]), H_to_framework_O_A=float(np.linalg.norm(v, axis=1).min())))
    low = min(x["after"] for x in E); was = st.get(f"bind_{guest}", i)["energy_kJ_mol"]; return dict(sitting=sitting, sitting_kJ_mol=b["energy_kJ_mol"], queue=was, relaxed=E, lowest=low, lower_by=was - low)


if __name__ == "__main__":
    st = store.reader(prov.ROOT / "results/screen/all/store.sqlite"); done = json.loads(OUT.read_text()) if OUT.exists() else {}
    if sys.argv[1:] == ["swap"]:
        with prov.exclusive("start test"):
            for i, sitting, guest in (("Sc66943f59217886", "HMF", "levulinic_acid"), ("S0d15c4153b0bcac", "levulinic_acid", "HMF")):
                t = time.time(); r = done[f"{WHICH[i]} {guest} where {sitting} sits"] = swap(st, i, sitting, guest); OUT.write_text(json.dumps(done, indent=1)); print(WHICH[i], guest, "where", sitting, "sits:", [(round(x["before"], 1), round(x["after"], 1), round(x["H_to_framework_O_A"], 2)) for x in r["relaxed"]], f"queue {r['queue']:.1f}, {sitting} {r['sitting_kJ_mol']:.1f}, {time.time() - t:.0f} s", flush=True)
        sys.exit()
    with prov.exclusive("start test"):
        for i, name in WHICH.items():
            for guest in ("HMF", "levulinic_acid"):
                if f"{name} {guest}" in done: continue
                t = time.time(); r = done[f"{name} {guest}"] = five(st, i, guest); OUT.write_text(json.dumps(done, indent=1)); print(name, guest, f"queue {r['queue']:.1f}", "relaxed", [round(x["after"], 1) for x in r["relaxed"]], f"lower by {r['lower_by']:.1f}, {time.time() - t:.0f} s", flush=True)
