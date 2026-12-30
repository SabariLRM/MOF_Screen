"""Three checks on the finished CP2K jobs: ghosts carry no dispersion, threads and ranks as asked, and (with 'repeat') one identical job run again."""
import os, subprocess, sys, tempfile, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from hmfscreen import dft, ml, prov

d = prov.ROOT / "dft/compare"; q = {p.stem: dft.parse(p.read_text(errors="replace")) for p in sorted(d.glob("*.out"))}
for a, b in (("ZIF-8", x) for x in ("HMF", "levulinic_acid", "water")): pass
for host in ml.HOSTS:
    for g in ml.GUESTS:
        t = f"{host}_{g}"; pairs = ((f"{t}_host_full_basis", f"{host}_host"), (f"{t}_guest_full_basis", f"{t}_guest"))
        for x, y in pairs:
            if x in q and y in q and None not in (q[x]["dispersion_Eh"], q[y]["dispersion_Eh"]): print(f"{x}: dispersion with ghosts minus without = {(q[x]['dispersion_Eh'] - q[y]['dispersion_Eh']) * dft.EH:.6f} kJ/mol")
print("jobs", len(q), "converged", sum(r["converged"] for r in q.values()), "ranks and threads", {(r["ranks"], r["threads"]) for r in q.values()}, "versions", {r["version"] for r in q.values()}, "smallest gap eV", min((r["gap_eV"] for r in q.values() if r["gap_eV"] is not None), default=None))
if sys.argv[1:2] == ["repeat"]:
    t = sys.argv[2]; w = Path(tempfile.mkdtemp()); (w / f"{t}.inp").write_text((d / f"{t}.inp").read_text()); o = w / f"{t}.out"
    if o.exists(): o.unlink()          # a stale output would be appended to
    with prov.exclusive("cp2k repeat"):
        a = time.time(); subprocess.run([ml.CP2K, "-i", f"{t}.inp", "-o", o.name], cwd=w, env={**os.environ, "OMP_NUM_THREADS": str(ml.THREADS)}, capture_output=True)
    r = dft.parse(o.read_text(errors="replace")); print("repeat", t, round(time.time() - a), "s; energy difference, Eh:", None if r["energy_Eh"] is None else r["energy_Eh"] - q[t]["energy_Eh"], "against EPS_SCF 1e-6")
