"""Stage 7: HMF against water and its real competitors, and the pH prediction.

Selectivity is only ever a property of a mixture. The simulation is a grand canonical run of
HMF, levulinic acid, formic acid and water at the feed's composition; it needs a force field that
reproduces measured isotherms. If stage 6 did not validate one, every loading is None and the
inputs are written and checked instead, so the run can be made when a validated model exists.
What has been measured in mixtures is in results/literature.json.
"""
from __future__ import annotations
import json, os, subprocess, sys
import numpy as np
from . import db, prov, rank, raspa, validate
from .sources import resolve
from .framework import Framework
from .stability import MW, scenario_pH

R, KCAL, CYCLES = 8.314462618, 4184.0, 200_000
SOLUTES = ("HMF", "levulinic_acid", "formic_acid")          # sugars: no guest model was built; published mixtures show no uptake on the MOFs tested


def fugacity(name, T) -> float:
    """Pa at the feed's concentration. The cost of leaving water is counted here and nowhere else in this stage."""
    c = prov.cfg("operating")["feed"]["concentrations_g_per_L"][name] / MW[name] * 1000; h = prov.load("results/hydration.json")["guests"][name]
    e = np.array([x["gas_Eh"] for x in h]); w = np.exp(-(e - e.min()) * 627.509474 * KCAL / (R * T)); w /= w.sum()
    return float(c * R * T / (w * np.exp(-np.array([x["dG_hyd_kcal"] for x in h]) * KCAL / (R * T))).sum())


def mixture(cid, d, cycles) -> dict:
    """RASPA input for HMF, levulinic acid, formic acid and water in one framework."""
    from . import guests
    T = prov.cfg("operating")["feed"]["temperature_K"]; f = Framework(prov.ROOT / db.cif(cid)); w = prov.cfg("operating")["water_vapour_pressure"]; f_w = 1e5 * 10 ** (w["A"] - w["B"] / (T + w["C"]))
    parts = {n: (guests.model(n), fugacity(n, T)) for n in SOLUTES} | {"water": (raspa.spce(), f_w)}
    raspa.write_mixture(d, f, f.atoms.info["q"], parts, cycles, T); return {n: p for n, (_, p) in parts.items()}


def accepted(d) -> bool:
    """Does RASPA read the input and finish? Run at 5 cycles; its loadings mean nothing and are not kept."""
    s = d / "simulation.input"; full = s.read_text(); s.write_text(full.replace(f"NumberOfCycles {CYCLES}", "NumberOfCycles 5").replace(f"NumberOfInitializationCycles {CYCLES // 4}", "NumberOfInitializationCycles 0"))
    try: r = subprocess.run([str(raspa.HOME / "bin/simulate"), "simulation.input"], cwd=d, env=dict(os.environ, RASPA_DIR=str(raspa.HOME), DYLD_LIBRARY_PATH=str(raspa.HOME / "lib")), capture_output=True, text=True, timeout=300)
    finally: s.write_text(full)
    out = next(iter((d / "Output/System_0").glob("*.data")), None); ok = bool(out and "Simulation finished" in out.read_text() and "Error" not in r.stdout + r.stderr)
    for x in ("Output", "Restart", "VTK", "Movies", "CrashRestart"): subprocess.run(["rm", "-rf", str(d / x)])
    return ok


def ph_lever() -> dict:
    """The prediction in config/stages.yaml against the one published mixture measured on both sides of the acids' pKa."""
    K = {k: v["value"] for k, v in prov.cfg("operating")["pKa"].items()}; share = lambda pH: {a: 1 / (1 + 10 ** (pH - k)) for a, k in K.items()}
    X = sorted((x for x in map(resolve, prov.cfg("literature")["selectivity"]) if x["adsorbent"] == "BD-11 resin"), key=lambda x: x["pH"]); lo, hi = X
    rise = {a: hi["alpha"][a] / lo["alpha"][a] for a in (*K, "glucose")}
    return dict(neutral_fraction={s: share(p) for s, p in scenario_pH().items()}, measured=dict(adsorbent=lo["adsorbent"], pH=[lo["pH"], hi["pH"]], alpha={a: [lo["alpha"][a], hi["alpha"][a]] for a in rise}, rise=rise, neutral_fraction=[share(x["pH"]) for x in X],
                HMF_uptake_mg_g=[lo["uptake_mg_g"]["HMF"], hi["uptake_mg_g"]["HMF"]], doi=lo["doi"], access=lo["access"], where=lo["where"]), rises_for_the_acids=all(rise[a] > 1 for a in K), rises_more_than_for_glucose=all(rise[a] > rise["glucose"] for a in K),
                tested_on_a_mof=False, verdict="direction supported on one polymer; untested on any MOF",
                caveat="One resin, with factors printed at two pH values and no stated error. Its authors say the uptake of levulinic acid falls sharply above pH 4 and the factors stay about the same from pH 7.02 to 9.90, which is where the pKa puts the change. They explain it in two ways: the resin's surface turns negative above pH 3.37 and repels the levulinate ion, and the ion loses its hydrophobic contact and its hydrogen bonds to the amide groups. So the test fits the prediction without showing that hydrophobicity is the cause. HMF's factor over glucose, which has no charge to lose, rises too, by less.")


def main(args):
    h = prov.hashes([*rank.FILES, "results/validation.json", "results/validation_zif8.json", "results/hydration.json", "results/guests.json", "data/forcefield/spce.xml", *(f"src/hmfscreen/{m}.py" for m in ("compete", "raspa", "validate", "sources"))]); v = validate.verdict()
    top = next(r["coreid"] for r in rank.ranked("A_as_received")["supported"] if not r["metal_contacts"] and "error" not in prov.load("results/henry.json")["frameworks"][r["coreid"]]); d = prov.ROOT / "competition" / top.replace("[", "_").replace("]", "_"); d.mkdir(parents=True, exist_ok=True)
    fug = mixture(top, d, CYCLES)
    with prov.exclusive("compete"): ok = accepted(d)
    if v["validated"]: print("The force field is validated: run the command in results/competition.json for each shortlisted framework.", file=sys.stderr)
    none = {n: None for n in (*SOLUTES, "glucose", "fructose", "furfural", "water")}
    out = dict(status="not run", validation=v, reason=None if v["validated"] else "The classical model does not reproduce the measured HMF isotherms (stage 6), so no loading or selectivity from it is reported.", loadings_mol_kg=none, selectivity_HMF_over={n: None for n in ("levulinic_acid", "formic_acid", "glucose", "fructose", "furfural")},
               ranking_changes_without_water=None, prepared=dict(framework=top, folder=str(d.relative_to(prov.ROOT)), fugacity_Pa=fug, accepted_by_raspa=ok, input_sha256={p.name: prov.sha256(p) for p in sorted(d.iterdir()) if p.is_file()},
               command=f'cd {d.relative_to(prov.ROOT)} && RASPA_DIR="$OLDPWD/opt/raspa2" DYLD_LIBRARY_PATH="$OLDPWD/opt/raspa2/lib" "$OLDPWD/opt/raspa2/bin/simulate" simulation.input'), pH_lever=ph_lever())
    prov.write_record(prov.ROOT / "results/competition.json", stage="s7_competition", command="bin/run.py compete", tool="RASPA2 (input check only)", tool_version="2.0.47", inputs=h, output=out); print(json.dumps(out, indent=1))
