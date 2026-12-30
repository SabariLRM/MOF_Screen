"""Why does UMA miss DFT by more in some frameworks than in others? The queue's first thirteen geometries once more, with only the framework's hydrogens moved to normal bond lengths.
X-ray structures put hydrogens too close to their atoms (C-H about 0.95 A instead of 1.089; 10.1107/S0108768110012048). Expected before the first run: if that misleads UMA, its energy moves towards DFT and
DFT's own hardly changes. Result: in ZIF-8, the one framework among them whose hydrogens were far off, HMF moved from -89.4 to -66.1 kJ/mol with UMA and from -72.1 to -70.9 with DFT. Since then heavy.bind
corrects the hydrogens of every framework first. hydrogen_test_geometries.json holds the geometries as they were before.

python dev/hydrogen_test.py                 UMA for every geometry
python dev/hydrogen_test.py dft ID GUEST    and DFT for one of them (three runs, about 15 minutes)
python dev/hydrogen_test.py isotherms       UMA against the two measured isotherms once more, with such hydrogens (about 30 minutes)

The last one repeats the test that UMA failed (results/ml_isotherms.json, which stays as it is) with the same code, limits and random numbers. Its NU-1000 file has C-H bonds of 0.93 A, its ZIF-8 file of 1.03 A.
Expected before the first run: if short hydrogens are why HMF binds too strongly in NU-1000, its slope comes within the limit (log10 of model over experiment was +1.77, 0.88 is allowed). ZIF-8, where
HMF binds too weakly (-3.62, 1.48 allowed), gets no better. Both have to pass, so the verdict on UMA cannot change. Result: NU-1000 +0.47 (0.85 allowed), ZIF-8 -3.89 (1.54 allowed). Both as expected.
"""
import json, os, sys, tempfile, time; from concurrent.futures import ProcessPoolExecutor; from pathlib import Path; import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ase import Atoms
from ase.geometry import cellpar_to_cell
from hmfscreen import db, ml, prov
from hmfscreen.framework import Framework
from hmfscreen.screen import heavy
OUT = Path(__file__).with_name("hydrogen_test.json"); OLD = json.loads(Path(__file__).with_name("hydrogen_test_geometries.json").read_text())


def normal(b):
    """The geometry with the framework's hydrogens on the same bonds at normal lengths, and how far they moved on average. The molecule and the heavy atoms stay."""
    n = b["n_host"]; X = np.array(b["xyz"], float); a = Atoms(b["symbols"][:n], positions=X[:n], cell=cellpar_to_cell(b["cell"]), pbc=True); Y = heavy.normal(a).positions; h = np.array(b["symbols"][:n]) == "H"
    X[:n] = Y; return X, float(np.linalg.norm(Y - a.positions, axis=1)[h].mean())


def energy(b, X):
    n = b["n_host"]; r = heavy.uma(b["symbols"], np.array(cellpar_to_cell(b["cell"])), [X], guest=ml.is_guest(n, len(b["symbols"]) - n)); return float(r["energy"][0] - r["apart"][0])


def isotherms(ex, folder) -> dict:
    """The test of ml.isotherms on copies of its two structures whose hydrogens have normal bond lengths."""
    os.environ.update(PYTORCH_MPS_HIGH_WATERMARK_RATIO="0.6", PYTORCH_MPS_LOW_WATERMARK_RATIO="0.3"); out = {}
    for i, (name, x) in enumerate(prov.load("results/ml_isotherms.json")["frameworks"].items()):
        f = Framework(prov.ROOT / x["path"]); a = heavy.normal(f.atoms); p = Path(folder, f"{name}.cif"); q = f.atoms.info["q"]; a.info.clear(); p.write_text(db.cif_text(a, q, name)); r, raw = ml.one_isotherm(ex, name, str(p), x["T_K"], x["experiment_L_kg"], x["experiment_err"], 10_000_000 * (i + 1))
        out[name] = dict(hydrogens_moved_A=float(np.abs(a.positions - f.atoms.positions).max()), before={k: x[k] for k in ("model_L_kg", "log10_model_over_experiment", "within_tolerance")}, **{k: v for k, v in r.items() if k != "path"}); print(name, json.dumps({k: v for k, v in out[name].items() if k != "conformers"}), flush=True)
    return out


if __name__ == "__main__":
    done = json.loads(OUT.read_text()) if OUT.exists() else {}
    with prov.exclusive("hydrogen test"):
        if sys.argv[1:2] == ["isotherms"]:
            with ProcessPoolExecutor(7) as ex, tempfile.TemporaryDirectory() as t: done["isotherms"] = isotherms(ex, t)
        elif sys.argv[1:2] == ["dft"]:
            k = " ".join(sys.argv[2:4]); b = OLD[k]; X, _ = normal(b); t = time.time(); r = heavy.single_points(f"{k} normal", dict(b, xyz=np.round(X, 5).tolist(), energy_kJ_mol=b["UMA"]), prov.ROOT / "results/screen/all/heavy/hydrogen_test", 7200)
            done.setdefault(k, {})["DFT_with_normal_hydrogens"] = r["energy_kJ_mol"]; print(k, "DFT", round(r["energy_kJ_mol"], 1), f"{time.time() - t:.0f} s")
        else:
            for k, b in OLD.items():
                X, was = normal(b); e = energy(b, np.array(b["xyz"])); f = energy(b, X); done[k] = {**done.get(k, {}), "hydrogens_moved_on_average_A": was, "DFT": b["DFT"], "UMA": e, "UMA_with_normal_hydrogens": f}
                print(k, f"hydrogens moved {was:.3f} A | DFT {b['DFT']:.1f} | UMA {e:.1f} | with normal hydrogens {f:.1f}", flush=True)
    OUT.write_text(json.dumps(done, indent=1))
