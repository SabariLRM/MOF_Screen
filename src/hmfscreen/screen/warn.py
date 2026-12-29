"""Warnings on a framework that passed. They inform; none changes a verdict or a rank."""
from __future__ import annotations
import re
from collections import Counter
import numpy as np
from ase.data import atomic_numbers
from ase.geometry import find_mic
from .. import prov
from ..framework import NONMETAL
from . import clean, pores

LEWIS = "may bind levulinic or formic acid instead of HMF"
QUALITY = dict(hydrogens_added_on_carbon="hydrogens missing on carbon were added for the calculations", hydrogens_missing_on_oxygen_or_nitrogen="hydrogens seem to be missing on oxygen or nitrogen", disorder="the crystal is disordered; the most occupied alternative was used",
               counterions="counterions kept in the pores", unclear_molecule_kept="a molecule that may be an ion or a solvent was kept", metal_complex_kept="a separate metal complex was kept in the pores", held_by_long_bonds="the framework is held together only by long metal contacts",
               water_without_hydrogens_removed="oxygen atoms bound to nothing were removed as water", neutral_guest_not_a_common_solvent_removed="a neutral molecule that is not a common solvent was removed")
CHARGE = dict(undetermined="its charge balance could not be determined", node_protons_missing="the file lacks hydrogens on its metal node", protons_missing="the formula balances only if hydrogens are missing", node_hydroxide_unclear="the formula balances only if part of the water or hydroxide on its metal node has fewer hydrogens than in the file, or if hydroxide was removed with the solvent")


def surface_charge(c, acid, amine) -> tuple:
    """Likely sign of the framework's charge at pH 7 and why. A rough class from groups and formula, never a measured zeta potential."""
    ions = [m for a in c["audit"] if a["action"] == "kept" for m in re.findall(r"\(([+-])\d\)", str(a.get("what")))]; metal_ion = any(a["action"] == "kept" and re.fullmatch(r"(Li|Na|K|Rb|Cs|Mg|Ca|Sr|Ba)", str(a.get("what"))) for a in c["audit"])
    if "-" in ions and "+" not in ions and not metal_ion: return "positive", "the framework is balanced by loose anions"
    if ("+" in ions or metal_ion) and "-" not in ions: return "negative", "the framework is balanced by loose cations"
    if acid: return "negative", "it carries free carboxylic or sulfonic acid groups, which give up their proton well below pH 7"
    if amine.get("primary") or amine.get("secondary"): return "indeterminate", "it carries amine groups; those on aromatic rings stay neutral at pH 7, those on alkyl chains take up a proton"
    if any(c["carboxylate_oxygens_per_metal"].values()): return "negative", "protons on zirconium and hafnium nodes come off below pH 7: titrated pKa 3.5 to 3.6 for the bridging hydroxide and 6.2 to 6.8 for bound water in UiO-66 and MOF-808 (10.1039/C5TA07687K, accepted manuscript); no zeta potential was looked up"
    if c["charge"]["verdict"] == "balanced" and not c["open_metals"]: return "approximately neutral", "the formula is neutral and no group that gains or loses a proton near pH 7 was recognised; real particles carry some charge from defects and edges"
    return "indeterminate", "no group or ion settles it, and no measured value was looked up"


def acid_groups(f) -> int:
    """Carboxylic and sulfonic acid groups that still hold their proton and touch no metal."""
    n = 0
    for i in range(f.n):
        if f.sym[i] == "O" and f.count(i, "H") == 1 and len(f.nb[i]) == 2:
            j = next(j for j, _ in f.nb[i] if f.sym[j] != "H"); o = [k for k, _ in f.nb[j] if f.sym[k] == "O"]; n += (f.sym[j] == "C" and len(o) == 2) or (f.sym[j] == "S" and len(o) >= 3)
    return n


def without_metal(text) -> dict:
    """In how many directions a framework still holds together once its metals are taken out."""
    f = pores.load(text); return dict(rank=max((p["rank"] for p in clean.components(clean.Graph(f.atoms[~f.metal]))), default=0))


GASES = {"CO": "carbon monoxide", "N2": "nitrogen", "NO": "nitric oxide", "CO2": "carbon dioxide", "O2S": "sulfur dioxide", "H2S": "hydrogen sulfide"}


def on_metals(text) -> dict:
    """Gas molecules that one metal atom holds, as in a crystal measured under a gas, and hydrogen atoms whose nearest neighbour is a metal: {gas: {name: {metal: n}}, hydride: {metal: n}}."""
    f = pores.load(text); gas, hydride = {}, Counter()
    for c in f.fragments:
        if len(c) > 3: continue
        m = {j for a in c for j, _ in f.nb[a] if f.metal[j]}; name = GASES.get(clean.formula([str(f.sym[a]) for a in c])); a = next(iter(c))
        if name and len(m) == 1: gas.setdefault(name, Counter())[str(f.sym[m.pop()])] += 1
        elif len(c) == 1 and f.sym[a] == "H":
            _, r = find_mic(f.pos - f.pos[a], f.cell); r[a] = np.inf; j = int(r.argmin())
            if f.metal[j]: hydride[str(f.sym[j])] += 1
    return dict(gas={k: dict(v) for k, v in gas.items()}, hydride=dict(hydride))


def stripped(c, label, sibling) -> str | None:
    """Why the metals seem to have lost bound water or solvent. sibling: another file of the same crystal that still has it."""
    if not c["open_metals"]: return None
    m = ", ".join(f"{n} {e}" for e, n in c["open_metals"].items())
    if sibling: return f"{m} have an empty site, and {sibling} still holds a ligand there"
    if any(x in (label or "") for x in ("all solvent removed", "bound solvent")): return f"{m} have an empty site, and the collection removed bound solvent from this file"
    return None


def warnings(c, props, label=None, sibling=None, made="unknown", second="not looked for") -> dict:
    """{kind: text}. props: the property records of the framework, where they exist. second: what confirms that the file holds the whole crystal."""
    r = prov.cfg("risks"); w = {}; metals = set(c["metals"]); con = props.get("contacts") or {}; amine = con.get("amines") or {}
    if c["open_metals"]: w["bare_metal"] = "bare, Lewis-acidic " + ", ".join(sorted(c["open_metals"])) + f" sites; they {LEWIS} and carry water in use"
    if low := {m: v for m, v in c["carboxylate_oxygens_per_metal"].items() if v < 3.99}: w["open_node"] = "; ".join(f"{m} node with {v:.1f} of 4 carboxylate oxygens per metal" for m, v in low.items()) + f": its other sites {LEWIS}"
    if t := sorted({a["what"] for a in c["audit"] if a["action"] == "kept" and a.get("what") in atomic_numbers and a["what"] not in NONMETAL}): w["lone_metal"] = f"{', '.join(t)} atoms in the pores touch nothing in this file: loose ions whose water was not located, or atoms whose partners are missing"
    if s := stripped(c, label, sibling): w["stripped_water"] = f"coordinated water or solvent seems to be missing: {s}. Hydrophobicity and rank are unreliable"
    if amine: w["amines"] = "accessible " + ", ".join(f"{k} amine" for k in amine) + " groups may attract levulinic and formic acid"
    if t := [f"{m} ({k})" for k, v in r["toxic"]["classes"].items() for m in sorted(metals & set(v))]: w["toxic"] = f"toxic metal: {', '.join(t)} in ICH Q3D(R2)"
    if t := sorted(metals & set(r["radioactive"]["elements"])): w["radioactive"] = "radioactive: " + ", ".join(t)
    if t := [f"{m} {v:g} mg/kg" for m, v in r["scarce"]["mg_per_kg"].items() if m in metals]: w["scarce"] = "scarce in the Earth's crust: " + ", ".join(t)
    if second is None: w["one_source"] = "no second source confirms that the file holds the whole crystal; if a net or a cluster is missing from it, the pores are narrower than calculated"
    if made == "hypothetical": w["hypothetical"] = "its source describes it as a computer-made structure and says nothing of a synthesis"
    if c["rank"] < 3: w["low_dimensional"] = f"{('separate molecules', 'chains', 'layers')[c['rank']]} held together by weak forces: the pores exist only as long as the packing does"
    if (props.get("without_metal") or {}).get("rank") == c["rank"] > 0: w["covalent"] = "the framework holds together without its metals: a covalent organic framework that carries metal, not a metal-organic framework in the strict sense"
    on = props.get("on_metals") or {}
    if g := on.get("gas"): w["gas_loaded"] = " and ".join(f"{k} sits on its {', '.join(sorted(m))} atoms" for k, m in g.items()) + " in this file. If the crystal was measured under that gas, these sites are bare or hold water in use"
    if h := on.get("hydride"): w["hydride"] = f"hydrogen atoms that only {', '.join(sorted(h))} holds, as in a metal hydride, which water can turn into a hydroxide"
    if q := CHARGE.get(c["charge"]["verdict"]): w["charge"] = q
    if x := [v for k, v in QUALITY.items() if k in c["flags"]]: w["structure"] = "; ".join(x)
    if x := [n for n in c["coordinated"] if n not in ("water", "hydroxide", "oxygen without hydrogens")]: w["bound_solvent"] = f"the crystal holds {', '.join(x)} on its metals, which water would replace"
    return w
