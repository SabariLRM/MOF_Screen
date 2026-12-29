"""The words of report/REPORT.md. The records come from report.py; so() there refuses a sentence they do not support."""
from __future__ import annotations
import csv, json, math, re
from . import channels, gates, identity, literature, prov, rank, tested
from .all import ORDER
from .report import A, ACCESS, B, EVIDENCE, GATE, SOLUTE, evidence, link, md, so, span
from .sources import resolve
from .validate import R as GAS

n0 = lambda x: f"{x:,.0f}"
ID = {"UiO-66": "2015[Zr][fcu]3[ASR]1", "UiO-67": "2015[Zr][fcu]3[ASR]2", "ZIF-8": "2015[Zn][sod]3[ASR]1", "ZIF-8 copy": "2011[Zn][sod]3[ASR]3", "NU-1000": "2019[Zr][csq]3[ASR]1"}


def factor(x) -> str:
    """10 to the size of a log ratio, with its direction."""
    return amount(10 ** abs(x))


def amount(f) -> str:
    """Two significant figures in words: 3.2, 14, 2,000, 16 million."""
    f = float(f"{f:.2g}"); return f"{f / 1e6:,.0f} million" if f >= 1e6 else f"{f:,.0f}" if f >= 10 else f"{f:.2g}"


def off(x) -> str: return f"{factor(x)} times too {'strongly' if x > 0 else 'weakly'}"


def alpha(D, name, other, pH=None): return next(r for r in D["literature"]["selectivity"] if r["adsorbent"] == name and r["other"] == other and (pH is None or r["pH"] == pH))


def refit(D, pH, other): return next(c for c in D["literature"]["checks"] if c["what"].startswith(f"BD-11 at pH {pH}: HMF over {other}"))["worked_out"]


def names(L) -> str: L = list(L); return L[0] if len(L) == 1 else ", ".join(L[:-1]) + " and " + L[-1]


def acid_evidence(R) -> list:
    """Untested first-tier frameworks whose own paper, or a sister's, covers the acidic feed's pH."""
    pH = tested.stability.scenario_pH()[A]; return [r for r in rank.untested(R[A]["supported"]) if r["tier"] == 1 and r["stability_evidence"] in ("this_framework", "same_series") and tested.near(r["stability_pH"], pH)]


# ---------------------------------------------------------------- the answer

def answer(D, R) -> str:
    c, note = prov.cfg("operating")["feed"]["concentrations_g_per_L"], prov.cfg("notes")["frameworks"]; T, U = ({r["name"]: r for r in R[s]["tested"]} for s in (A, B)); nu, bp, td = T["NU-1000"], T["MIL-53(Al)-BPDC"], T["MIL-53(Al)-TDC"]
    left = [r for r in T.values() if r["decision"] in ("ranked", "not comparable")]; least = min(len(r["missing"]) for r in left); uio, mil, hk, m808 = (alpha(D, n, "levulinic_acid")["alpha"] for n in ("UiO-66", "MIL-100(Al)", "HKUST-1", "MOF-808")); xad, lo, hi = alpha(D, "XAD761 resin", "levulinic_acid"), alpha(D, "BD-11 resin", "levulinic_acid", 2.78), alpha(D, "BD-11 resin", "levulinic_acid", 7.02)
    best = max((r for r in D["literature"]["selectivity"] if r["other"] == "levulinic_acid" and r["alpha"] and not (r["pH"] and r["pH"] > prov.cfg("operating")["pKa"]["levulinic_acid"]["value"])), key=lambda r: r["alpha"]); ratio = c["levulinic_acid"] / c["HMF"]; un = rank.untested(R[A]["supported"]); one = [r for r in un if r["tier"] == 1]; own = acid_evidence(R); shaky = [r for r in own if r["tier1_share"] < 0.5]; at = gates.attrition(A); bench = prov.cfg("benchmark")["frameworks"]
    P = [f"""# Which published MOFs could recover HMF from this biorefinery feed?

The feed holds {c['HMF']:.1f} g/L 5-hydroxymethylfurfural (HMF), {c['levulinic_acid']:.1f} g/L levulinic acid, {c['formic_acid']:.1f} g/L formic acid and {c['glucose']:.1f} g/L glucose in water at 298 K ({link(prov.cfg('operating')['feed']['source_doi'])}). Its acids put it at pH {D['stability']['pH'][A]:.1f}. The pipeline screened {n0(at[0]['left'])} crystal structures ({n0(at[0]['frameworks_left'])} different frameworks) from the open part of the CoRE MOF 2024 database, and collected the published HMF measurements that could be found on {len(bench)} MOFs, {sum(bool(b.get('coreid')) for b in bench)} of which are in the database.

Two cases are ranked. The main one is the feed as it is: taking HMF out early keeps the acid from destroying it. The second is the feed neutralised to pH 7, which helps the separation but can only follow the reaction.

## The answer

**No published MOF can be recommended for this feed yet.** {so(least >= 2, f"None has been shown to take up HMF, prefer it to levulinic acid, survive pH 2.2 and keep its capacity over cycles. Every measured framework that passes the checks still lacks at least {['zero', 'one', 'two', 'three'][least]} pieces of that evidence.")}
"""]
    P.append("\n".join([
        so(nu["rank"] == 1 and bp["rank"] == 2 and nu["stability"]["call"] == bp["stability"]["call"] == "supported", f"- **Closest for the acidic feed: NU-1000**, which takes up {span(nu)} mg/g at the feed's HMF concentration, then **MIL-53(Al)-BPDC**, {span(bp)} mg/g. NU-1000 is reported to survive stomach acid, without a stated pH; MIL-53(Al)-BPDC is reported stable from pH 2 to 11. Neither has been tested against levulinic or formic acid, or over repeated cycles."),
        so(td["stability"]["call"] == "contested" and td["low_mg_g"] > max(r["high_mg_g"] for n, r in T.items() if r["decision"] == "ranked" and n != "MIL-53(Al)-TDC"), f"- **Highest uptake in the ranking, but doubtful in acid: MIL-53(Al)-TDC**, {span(td)} mg/g. It partly decomposes at pH 1, and nothing between pH 1 and plain water has been tested."),
        so(uio < 1.3 and mil < 1.3 and m808 < 1 and T["HKUST-1"]["decision"] == "excluded" and hk > 4, f"- **Levulinic acid is the obstacle.** It outweighs HMF {ratio:.0f} to 1 in the feed. UiO-66 and MIL-100(Al) hardly tell the two apart (selectivity {uio:.2f} and {mil:.2f}), MOF-808 prefers the acid, and HKUST-1 ({hk:.1f}) is reported to break down in water. The resin XAD761, measured in this very feed ({xad['alpha']:.1f}), would hold {xad['hmf_per_other_at_feed']:.2f} g of HMF per gram of levulinic acid. " + so(best["adsorbent"] == "HCLR resin", f"The best factor found without raising the pH is {best['alpha']:.1f}, for the resin HCLR (quoted in another paper, pH not stated), which would give {best['hmf_per_other_at_feed']:.1f} g per gram.")),
        so(hi["alpha"] > 10 * lo["alpha"] and U["MIL-53(Al)-TDC"]["rank"] == 1, f"- **Neutralising the feed is the strongest lever known.** On the BD-11 resin, going from pH 2.8 to 7.0 raised the selectivity for HMF over levulinic acid from {lo['alpha']:.1f} to {hi['alpha']:.0f}, or from {refit(D, 2.78, 'levulinic_acid'):.1f} to {refit(D, 7.02, 'levulinic_acid'):.0f} by the same paper's isotherm fit. No MOF has been tested this way. At pH 7 MIL-53(Al)-TDC takes up the most HMF of the frameworks with published support for their stability."),
        f"- **{len(un)} untested frameworks pass every check for the acidic feed,** {len(one)} of them in the first tier. That is an order for measuring them. It does not predict how much HMF they take up.",
        simulation_line(D)]))
    P.append(f"""### What to measure first

1. NU-1000, MIL-53(Al)-BPDC and MIL-53(Al)-TDC in the full feed at pH 2.2: HMF, levulinic acid and formic acid together, then diffraction and dissolved metal after a day in the liquid.
2. The same three at pH 7.0. This would test the effect of pH on a MOF for the first time.
3. At least five uptake and ethanol-regeneration cycles on whichever framework passes.
4. From the untested list, {names(note[r['coreid']]['name'].split(',')[0] for r in own)}. {so(len(own) == 2, 'They are the only two in the first tier with a published stability test, on themselves or a sister framework, that covers pH 2.2.')} {names(f"{note[r['coreid']]['name'].split(',')[0]} holds its place in the tier in only {100 * r['tier1_share']:.0f}% of the trials" for r in shaky) + '.' if shaky else ''}""")
    return "\n\n".join(P)


def simulation_line(D) -> str:
    a, b, u = D["validation"]["structures"]["as_measured"], D["validation_zif8"]["models"]["this work's charges"], D["ml_isotherms"]["frameworks"]
    return so(not a["within_tolerance"] and not b["within_tolerance"] and not D["ml_isotherms"]["validated"], f"- **No uptake or selectivity is predicted by simulation.** The classical model misses the first slope of both measured isotherms it was tested on: HMF binds {off(a['log10_model_over_experiment'])} in NU-1000 and {off(b['log10_model_over_experiment'])} in ZIF-8. The machine-learned model UMA fails the same test ({off(u['NU-1000']['log10_model_over_experiment'])} in NU-1000, {off(u['ZIF-8']['log10_model_over_experiment'])} in ZIF-8). ") + filled_short(D)


# ---------------------------------------------------------------- rankings

def measured_table(X, scenario) -> str:
    out = []
    for c, title in (("supported", "Stability supported"), ("contested", "Stability contested")):
        rows = [r for r in X if r["decision"] == "ranked" and r["stability"]["call"] == c]
        if rows: out.append(f"**{title}**\n\n" + md(["Rank", "Framework", "HMF uptake at 5.02 g/L, mg/g", "Stability evidence", "Still to be measured", "Uptake from"], [[r["rank"], r["name"], span(r), f"{evidence(r['stability']).split(': ', 1)[1]} ({link(r['stability']['doi'])}, {ACCESS[r['stability']['access']]})", "; ".join(r["missing"]), f"{link(r['doi'])} ({ACCESS[r['access']]})"] for r in rows]))
    rest = [r for r in X if r["decision"] != "ranked"]; what = {"not comparable": "Not comparable", "set aside": "Set aside", "excluded": "Excluded"}
    return "\n\n".join([*out, "**Measured, but not ranked**\n\n" + "\n".join(f"- **{r['name']}** ({what[r['decision']].lower()}): {r['why'].rstrip('.')}." + (f" Evidence: {link(r['stability']['doi'])}." if r["decision"] == "excluded" else f" Source: {link(r['doi'])}.") for r in rest)])


def untested_table(X) -> str:
    note = prov.cfg("notes")["frameworks"]; f = lambda x, d: None if x is None else f"{x:.{d}f}"
    return md(["Framework", "Database entry", "HMF that fits, mg/g", "Stackable faces, mmol/g", "Hydrogen-bond sites, mmol/g", "Hydrophobicity", "Stays in tier 1", "Stability evidence", "Caution", "Structure from"],
              [[note.get(r["coreid"], {}).get("name", "not checked by hand"), f"`{r['coreid']}`", n0(r["room"]), f(r["pi"], 1), f(r["hbond"], 1), f(r["dry"], 1), f"{100 * r['tier1_share']:.0f}%", evidence(dict(call=r["stability"], evidence=r["stability_evidence"], pH_tested=r["stability_pH"])).split(": ", 1)[1], ". ".join(x[0].upper() + x[1:] for x in [*r["flags"], *filter(None, [note.get(r["coreid"], {}).get("caution", "").rstrip(".")])]) or "none", link(r["doi"])] for r in X])


def control(X) -> str:
    """The brief's negative control beside the measured frameworks."""
    r = resolve(next(x for x in prov.cfg("benchmark")["references_not_mofs"] if x.get("role") == "negative control")); v, e = literature.langmuir(r["fitted"], prov.cfg("operating")["feed"]["concentrations_g_per_L"]["HMF"]); s = r["takes_sugar_mg_g"]
    return so(v - e > max(x["high_mg_g"] for x in X if x["decision"] == "ranked"), f"**Uptake alone is not enough.** By its published fit, the {r['name']} would take up {v:.0f} ± {e:.0f} mg/g at the feed's HMF concentration, more than any framework here. It is the negative control, because it also takes up {s['glucose']} mg/g of glucose and {s['fructose']} mg/g of fructose, where NU-1000 took none ({link(r['doi'])}, {ACCESS[r['access']]}). A ranking by uptake would put it first. So this order shows which frameworks hold much HMF, not which ones separate it.")


def tier_of(R, name) -> str:
    r, X = next((r, X) for X in (R["supported"], R["contested"], R["unknown"]) for r in X if r["measured"] and r["measured"]["same_material"] and r["measured"]["name"] == name); return f"tier {r['tier']} of {max(x['tier'] for x in X)}"


def acidic(D, R) -> str:
    X = R[A]; un = rank.untested(X["supported"]); one = [r for r in un if r["tier"] == 1]; con = [r for r in rank.untested(X["contested"]) if r["tier"] == 1]; s = rank.sensitivity(un); drop = [s[f"without {c}"]["stay"] for c in rank.CHANNELS]; note = prov.cfg("notes")["frameworks"]; ev = {k: sum(r["stability_evidence"] == k for r in un) for k in EVIDENCE}
    return f"""## Ranking for the acidic feed (pH 2.2)

### Frameworks with a measured HMF uptake

They are ordered by uptake at the feed's 5.02 g/L HMF, read from each paper's own isotherm. Frameworks whose ranges overlap share a rank. All isotherms were measured with HMF alone in plain water and in different laboratories, so the order compares papers, not one experiment.

{measured_table(X['tested'], A)}

{control(X['tested'])}

### Untested frameworks to measure first

{len(un)} further frameworks pass every check and have some published support for stability in acid. For {ev['metal_linker_class']} of them that support is only for their class of metal and linker. They are sorted by four things that can be computed from structure:

- **HMF that fits:** molecules placed at random in the rigid crystal until no more fit. It is not an uptake: NU-1000 fits {n0(D['packing']['frameworks'][ID['NU-1000']]['packed_mg_g'])} mg/g and takes up 240.
- **Stackable faces:** aromatic rings of the framework that HMF's ring can lie against without a clash.
- **Hydrogen-bond sites:** framework donors and acceptors that HMF can reach without a clash.
- **Hydrophobicity:** how weakly the dry framework attracts water. Higher means more hydrophobic.

Tier 1 holds the frameworks that no other matches or beats on all four. There is no order inside a tier, and nothing is weighted, because only two measured frameworks in the database have a comparable uptake. "Stays in tier 1" is the share of trials in which the framework keeps its place. In each trial the values move within their errors. The attraction to water comes from one of three calculations: as published, with another method for the atoms' charges, or with a softer hydrogen on O-H and N-H groups. The contacts are counted either strictly or with small overlaps between atoms allowed.

{untested_table(one)}

{len(con)} more first-tier frameworks have contested stability in acid: {names(f"{note.get(r['coreid'], {}).get('name', 'unnamed')} (`{r['coreid']}`)" for r in con)}. For {len(X['unknown'])} others no stability evidence was found, and {len(X['no_room'])} could not be packed with any HMF, although {sum(bool(D['channels']['frameworks'][r['coreid']]['overlap_allowed'].get('placements_that_fit')) for r in X['no_room'])} of them have room for one molecule if atoms may overlap by up to 0.4 Å. All are listed in [shortlist_A.csv](shortlist_A.csv).

**How far to trust the tiers.** They do not separate the frameworks known to work: NU-1000 falls in {tier_of(X, 'NU-1000')} and UiO-66 in {tier_of(X, 'UiO-66')}. Leaving out one of the four measures keeps {min(drop)} to {max(drop)} of the {s['without room']['of']} first-tier frameworks. Changing the method for the atoms' charges keeps {s['EQeq charges instead of PACMAN']['stay']}, the softer hydrogen {s['softer hydrogen on oxygen and nitrogen']['stay']}, and allowing atoms to overlap by up to 0.4 Å {s['small overlaps allowed']['stay']}."""


def neutral(D, R) -> str:
    X = R[B]; un = rank.untested(X["supported"]); one = [r for r in un if r["tier"] == 1]; before = {r["coreid"] for r in rank.untested(R[A]["supported"]) if r["tier"] == 1}; note = prov.cfg("notes")["frameworks"]; new = [r for r in one if r["coreid"] not in before]; same = [r for r in one if r["coreid"] in before]
    return f"""## Ranking if the feed is neutralised to pH 7

Levulinic and formic acid then carry a charge ({100 * (1 - D['competition']['pH_lever']['neutral_fraction'][B]['levulinic_acid']):.1f}% and {100 * (1 - D['competition']['pH_lever']['neutral_fraction'][B]['formic_acid']):.2f}% of their molecules), and more frameworks survive. The price is leaving the acid that makes the HMF. The salts are a new risk: formate and levulinate may attack zirconium nodes, and that has not been tested.

{measured_table(X['tested'], B)}

Of {len(un)} untested frameworks with supporting evidence, {len(one)} are in the first tier: {len(same)} of those listed for the acidic feed, and {names(f"{note.get(r['coreid'], {}).get('name', 'unnamed')} (`{r['coreid']}`)" for r in new)}. For {len(X['unknown'])} more, no stability evidence was found. All are in [shortlist_B.csv](shortlist_B.csv)."""


# ---------------------------------------------------------------- exclusions

def excluded(D) -> str:
    a, b = gates.attrition(A), gates.attrition(B); v = gates.verdicts(A); st, geo = D["stability"]["frameworks"], D["geometry"]["frameworks"]; low = D["geometry"]["lower_A"]; near = sorted((geo[i]["pld"], i) for i, x in v.items() if x["failed"] == "s2_geometry" and x["kind"] == "rigid-pore geometry" and geo[i]["pld"] >= low - 0.05 and st[i][A]["call"] != "degrades"); doubt = [i for i, g in geo.items() if "doubt" in g]
    cls = sum(x["failed"] == "s3_stability" and x["kind"] == "metal_linker_class" for x in v.values()); n3 = next(r["removed"] for r in a if r["gate"] == "s3_stability")
    return f"""## What was excluded, and why

{md(['Check', 'Entries left, acidic feed', 'Frameworks left', 'Entries left, neutral feed', 'Frameworks left'], [[GATE[x['gate']], n0(x['left']), n0(x['frameworks_left']), n0(y['left']), n0(y['frameworks_left'])] for x, y in zip(a, b)])}

A framework is excluded at the first check it fails, and every one is listed with its reason in [exclusions_A.csv](exclusions_A.csv) and [exclusions_B.csv](exclusions_B.csv).

- **Pore opening:** HMF's narrowest width is {low:.2f} Å. Anything narrower is rejected unless published work shows that molecules of HMF's size get in. {n0(D['geometry']['counts']['band'])} entries lie between {low:.2f} and {D['geometry']['upper_A']:.2f} Å, where the answer depends on how HMF turns. They pass with a flag ([pore_size_band.csv](pore_size_band.csv)).
- **Acid:** {n3} entries fail, {cls} of them on evidence for their class of metal and linker and not for the framework itself.
- **Most likely wrong exclusions:** {names(f"`{i}` ({p:.2f} Å)" for p, i in near)} miss the pore limit by 0.05 Å or less and are not known to fail in acid. For {len(doubt)} others the literature reports uptake of a molecule as large as HMF without showing that it went into the pores. UiO-66 was once rejected this way, and wrongly."""


def wider(D) -> str:
    """What the screen of all supplied files did, and where its own report is."""
    d = prov.ROOT / "results/screen/all"; c = json.loads((d / "summary.json").read_text()); s = c["status"]; so(c["where"] == "full" and c["frameworks_ranked"] > 0, "the screen of all supplied files is complete")
    with open(d / "ranking.csv", encoding="utf-8") as f: R = list(csv.DictReader(f))
    top = [r for r in R if r["ranked_by"] == "measured HMF uptake"]; acid = [r for r in R if not r["measured_HMF_uptake_doi"] and r["synthesis_status"] == "made" and r["stability_pH_2.2"] == "supported"]; paper = lambda r, k: link(r[k].split(";")[0].strip()) if r[k] else "none"; made_in = lambda r: link(d[0].rstrip(".")) if (d := [r["structure_doi"]] if r["structure_doi"] else re.findall(r"10\.\d{4,9}/[^\s;:,]+", r["synthesis_evidence"])) else "none"; called = lambda r: r["name"] or r["source_identifier"] or r["original_filename"].rsplit(".", 1)[0]
    row = lambda r: [r["rank"], r["name"], " to ".join(dict.fromkeys(f"{float(r[k]):.0f}" for k in ("measured_HMF_uptake_low_mg_g", "measured_HMF_uptake_high_mg_g"))), r["status_pH_2.2"], r["status_pH_7"], r["original_filename"]]
    return f"""## The screen of all supplied crystal files

Everything above rests on the released part of CoRE MOF 2024. A second screen, `bin/run.py screen`, took in every crystal file supplied with this project: {n0(c['files'])} files in {len(c['datasets'])} collections, which hold {n0(c['structures'])} different structures. {n0(s['overall']['PASS'])} pass at pH 2.2 or at pH 7, {n0(s['overall']['FAIL'])} fail, {n0(s['overall']['REVIEW'])} need a closer look and {n0(s['overall']['COULD NOT ASSESS'])} could not be judged. The passing ones are {n0(c['frameworks_ranked'])} different frameworks. They stand in a recommended order for testing, which is not a prediction of uptake: the measured ones come first, by their uptake, and the rest by structure alone.

{md(['Place', 'Measured framework', 'Uptake at the feed, mg/g', 'pH 2.2', 'pH 7', 'Crystal used'], [row(r) for r in top])}

Of the frameworks for which no test with HMF was found, {n0(len(acid))} are reported as made and as surviving acid like the feed's. The first of them in that order are the most practical ones to try next:

{md(['Place', 'Framework', 'Metals', 'Pore opening, Å', 'Room for HMF, mg/g', 'Made in', 'Survives acid', 'Tested on'], [[r['rank'], called(r), r['metals'], f"{float(r['limiting_pore_diameter_A']):.1f}", f"{float(r['HMF_packing_capacity_mg_g']):.0f}", made_in(r), paper(r, 'stability_doi'), 'this framework' if r['stability_tested_on_pH_2.2'] == 'the exact MOF' else 'a sibling'] for r in acid[:10]])}

A sibling is another framework of the same series, such as one with another metal or a longer linker.

Its rules differ from those above in a few points, as its brief asks or because a mistake had come to light. An opening up to 1 Å too narrow goes to review instead of being rejected, and a charge that cannot be settled is no reason to fail. Files that lack their ions, or that draw hydrogens in impossible places around a sound framework, go to review too. The charge of a few kinds of linkers, such as porphyrins, is counted anew. Every difference between the two for the CoRE entries is explained one by one. The order, the exclusions with their reasons and the limits of that screen are in [its own report](../results/screen/all/REPORT.md)."""


# ---------------------------------------------------------------- selectivity, kinetics, regeneration

def selectivity(D) -> str:
    L = D["literature"]["selectivity"]; c = prov.cfg("operating")["feed"]["concentrations_g_per_L"]; p, k = D["competition"]["pH_lever"], prov.cfg("notes")["HMF"]["pKa"]; rows, seen = [], []
    for r in L:
        if r["other"] in SOLUTE and (r["adsorbent"], r["pH"]) not in seen: seen.append((r["adsorbent"], r["pH"]))
    val = lambda r: None if r is None else "no uptake of the acid seen" if r["alpha"] is None else f"{r['alpha']:.2g}" if r["alpha"] < 1 else f"{r['alpha']:.1f}"
    for a, pH in seen:
        q = {o: next((r for r in L if (r["adsorbent"], r["pH"], r["other"]) == (a, pH, o)), None) for o in SOLUTE}; r = q["levulinic_acid"] or q["formic_acid"]; g = q["levulinic_acid"] and q["levulinic_acid"]["hmf_per_other_at_feed"]
        rows.append([a, r["kind"], *(val(q[o]) for o in SOLUTE), None if g is None else f"{g:.2g}", pH if pH else "feed's own" if a.startswith("XAD761") else "not stated", f"{link(r['doi'])} ({ACCESS[r['access']]})"])
    mof = sorted({r["adsorbent"] for r in L if r["kind"] == "MOF" and r["other"] in ("glucose", "fructose") and r["alpha"] is None})
    return f"""## Selectivity against the acids and sugars

Selectivity is the ratio of uptakes divided by the ratio of concentrations, for solutes measured together. 1 means no preference. Because the feed holds {c['levulinic_acid'] / c['HMF']:.1f} times more levulinic acid than HMF by mass, a selectivity of 4 only gives equal weights on the adsorbent.

{md(['Adsorbent', 'Kind', 'HMF over levulinic acid', 'HMF over formic acid', 'g HMF per g levulinic acid in this feed', 'pH', 'Source'], rows)}

- **Sugars are the easy part.** {so({'NU-1000', 'UiO-66', 'ZIF-8'} <= set(mof), f"No sugar uptake was detected on {names(mof)}.")} MOF-808 is the exception: it takes fructose and both acids and leaves HMF in solution, so it could polish an HMF stream but not capture HMF.
- **Furfural** has been measured against HMF only on two zinc azolates, and both prefer furfural (MAF-5 by {1 / alpha(D, 'MAF-5', 'furfural')['alpha']:.0f} to 1, MAF-6 by {1 / alpha(D, 'MAF-6', 'furfural')['alpha']:.1f} to 1; {link('10.1021/acs.iecr.0c01415')}, quoted in another paper).
- **No selectivity is simulated.** {'The classical model meets both measured isotherms once the pores are filled, but only for HMF alone. It would first have to reproduce a measured selectivity.' if D['filled_pores']['validated'] else 'That needs a model that reproduces measured isotherms, and neither model tested here does.'} The mixture run (HMF, both acids and water at this feed's composition) is written out for one framework and RASPA accepts it: see `results/competition.json`.
- All factors, with how each was obtained: [selectivity.csv](selectivity.csv).

### Does raising the pH help?

The prediction, written before it was tested: selectivity for HMF over levulinic acid rises as the pH passes the acid's pKa of {prov.cfg('operating')['pKa']['levulinic_acid']['value']}, because the acid becomes a charged ion and HMF does not change.

{so(p['rises_for_the_acids'] and not p['tested_on_a_mof'], f"The one mixture published on both sides of the pKa agrees. On the BD-11 resin the factor over levulinic acid went from {p['measured']['alpha']['levulinic_acid'][0]} to {p['measured']['alpha']['levulinic_acid'][1]} and over formic acid from {p['measured']['alpha']['formic_acid'][0]} to {p['measured']['alpha']['formic_acid'][1]} between pH {p['measured']['pH'][0]} and {p['measured']['pH'][1]} ({link(p['measured']['doi'])}). The size of the effect is uncertain: the paper's own isotherm fit gives {refit(D, 2.78, 'levulinic_acid'):.1f} to {refit(D, 7.02, 'levulinic_acid'):.0f} and {refit(D, 2.78, 'formic_acid'):.1f} to {refit(D, 7.02, 'formic_acid'):.0f}, and neither set has a stated error. **It has not been tested on any MOF.**")} The resin's authors give two reasons: its surface turns negative above pH 3.37 and repels the ion, and the ion loses its hydrophobic contact. So the result supports the direction without proving the cause.

HMF itself needs no pH check. Its pKa is given as {k['value']} ({link(k['doi'])}, without a source), so at pH 7 only about {1e6 * 10 ** (D['stability']['pH'][B] - k['value']):.0f} molecule in a million carries a charge."""


def kinetics(D) -> str:
    k = D["literature"]["kinetics"]; t, b = k["mil53_tdc"], k["breakthrough_min"]; slow = sorted(((v["0.2"]["min"], n) for n, v in b.items()), reverse=True); rows = []
    for r in map(resolve, prov.cfg("literature")["kinetics"]):
        v = r.get("value")
        if v is None and r["adsorbent"] == "MIL-53(Al)-TDC": v = f"half of the 60 min uptake after {t['minutes_to_half']:.0f} min, 90% after {t['minutes_to_90_percent']:.0f} min (read from the plot)"
        elif v is None and "relatives" in r["adsorbent"]: v = "in a column at 0.2 mL/min, HMF comes through after " + ", ".join(f"{m:.0f} min ({n})" for m, n in slow)
        elif v is None: v = "no rate was measured"
        rows.append([r["adsorbent"], v, r.get("conditions"), f"{link(r['doi'])} ({ACCESS[r['access']]})"])
    return f"""## How fast HMF is taken up

Speed matters because HMF left in the acid turns into levulinic and formic acid. The times below come from different doses and particle sizes and can be compared only within one paper.

{md(['Adsorbent', 'What was found', 'Conditions', 'Source'], rows)}

{so(t['minutes_to_90_percent'] < 60, 'MIL-53(Al)-TDC and ZIF-8 are close to full in well under an hour, while the amino biocarbon is still filling.')} No rate has been published for NU-1000 with HMF."""


def regeneration(D) -> str:
    rows = [[r["adsorbent"], r.get("solvent"), ", ".join(map(str, r["capacity_mg_g"])) if r.get("capacity_mg_g") else None, r["note"], f"{link(r['doi'])} ({ACCESS[r['access']]})"] for r in map(resolve, prov.cfg("literature")["regeneration"])]
    return f"""## Capacity over repeated cycles

{md(['Adsorbent', 'Solvent that removes HMF', 'HMF capacity in successive cycles, mg/g', 'Notes', 'Source'], rows)}

**ZIF-8 is the only MOF with a published HMF capacity over more than one cycle,** and it does not survive the acidic feed. For every ranked framework the working capacity over cycles is `None`. Ethanol is the solvent with the best record. NU-1000 must not be dried straight from water: it collapses unless the water is first replaced with a solvent such as acetone ({link('10.1039/c4cc02401j')}, abstract only)."""


# ---------------------------------------------------------------- simulation

def simulation(D) -> str:
    v, z, u = D["validation"], D["validation_zif8"], D["ml_isotherms"]["frameworks"]; rows = []
    def add(model, name, x, exp, tol, ok): rows.append([model, name, amount(x["model_L_kg"]), f"{exp:.0f}", off(x["log10_model_over_experiment"]), factor(tol), "yes" if ok else "**no**, though inside the limit (see below)" if x["within_tolerance"] else "**no**"])
    a = v["structures"]["as_measured"]; add("Classical", "NU-1000, as measured", a, v["experiment_L_kg"], a["tolerance_total_log10"], a["within_tolerance"] and a["converged"]); a = v["structures"]["database"]; add("Classical", "NU-1000, as the database has it", a, v["experiment_L_kg"], a["tolerance_total_log10"], a["within_tolerance"] and a["converged"])
    for k, m in z["models"].items(): add("Classical" + (", published charges" if k.startswith("published") else ""), "ZIF-8", m, z["experiment_L_kg"], m["tolerance_total_log10"], m["within_tolerance"] and m["converged"])
    for n in ("NU-1000", "ZIF-8"): add("UMA", n, u[n], u[n]["experiment_L_kg"], u[n]["tolerance_total_log10"], u[n]["within_tolerance"] and u[n]["converged"])
    for n in ("NU-1000", "ZIF-8"): x = u[n]["with_separate_runs_as_zero"]; add("UMA, usual recipe", n, x, u[n]["experiment_L_kg"], u[n]["tolerance_total_log10"], x["within_tolerance"] and u[n]["converged"])
    return f"""## Can any simulation be trusted here?

Before a model may predict anything, it has to reproduce two measured HMF isotherms, on NU-1000 and on ZIF-8, within the combined error of model and experiment. The limits were set before the runs and have not been changed. The number compared is the slope of the isotherm at low concentration. The classical model uses DREIDING and UFF for the framework's atoms, GAFF for HMF with charges fitted to its computed electrostatic potential, PACMAN charges for the framework, and the SMD water model for the cost of taking HMF out of water, which is counted once.

{md(['Energy model', 'Framework', 'Modelled, L/kg', 'Measured, L/kg', 'HMF binds', 'Allowed factor', 'Passes'], rows)}

{filled_words(D)}

{uma_words(D)}"""


def filled_results(D) -> dict:
    """How the filled-pore test ended for each framework."""
    return {n: "no answer" if not r["converged"] else "passes" if r["within_tolerance"] else "fails" for n, r in D["filled_pores"]["frameworks"].items()}


def filled_short(D) -> str:
    """The same in one sentence."""
    F, how = D["filled_pores"]["frameworks"], filled_results(D); say = {"passes": lambda n: f"passes on {n}", "fails": lambda n: f"fails on {n}, where HMF binds {off(-F[n]['log10_simulated_over_measured'])}", "no answer": lambda n: f"gives no answer for {n}"}
    return "With the pores filled, as they were in the experiments, the classical model finds the right concentration range in both frameworks, for HMF alone." if D["filled_pores"]["validated"] else "With the pores filled, as they were in the experiments, the classical model " + " and ".join(say[how[n]](n) for n in F) + "."


def filled_words(D) -> str:
    """The test with filled pores, in words for each way it can end."""
    F, C = D["filled_pores"]["frameworks"], D["filled_pores"]["raspa_cross_check"]; f1 = lambda x: "`None`" if x is None else f"{x:.2g}"; rows = []; out = filled_results(D)
    for n, r in F.items():
        s = r["simulated_half_g_L"]; d = r["log10_simulated_over_measured"]
        rows.append([n, f"{r['largest_measured_mg_g'] / 2:.0f}", f"{r['measured_half_g_L']:.1f}", f1(s["all"]), f"{f1(s['empty'])} / {f1(s['filled'])}", None if d is None else off(-d), None if r["tolerance_total_log10"] is None else factor(r["tolerance_total_log10"]), f"{r['largest_measured_mg_g']:.0f} / {r['largest_simulated_mg_g']:.0f}" if r["converged"] else None, {"passes": "yes", "fails": "**no**", "no answer": "**no answer**"}[out[n]]])
    good, bad, none = ([n for n in F if out[n] == w] for w in ("passes", "fails", "no answer")); V = D["filled_pores"]["validated"]; so(V == (len(good) == len(F)), "the filled-pore test is passed only if both frameworks pass")
    end = "Both frameworks pass. This does not undo the failed slope test, and it says nothing yet about mixtures or about other frameworks." if V else " ".join(([f"{names(good)} {'passes' if len(good) == 1 else 'pass'}."] if good else []) + [f"{n} fails: HMF is held {off(-F[n]['log10_simulated_over_measured'])} even with the pore filled." for n in bad] + ([f"For {names(none)} the runs from an empty and from a filled pore did not meet within a factor of two, so they give no answer, which counts as a failure."] if none else []) + ["The model is not validated, so simulated mixtures stay `None`."])
    return f"""### The same test with the pores filled

The slope describes an empty pore. The measured points belong to pores that already hold HMF, about one molecule per cage in ZIF-8 at the lowest concentration measured. So a second test was written down after the slope test had failed and before it was run: at which concentration does the framework hold half of the largest uptake measured? The same force field, charges and hydration energies were used in a grand canonical simulation that counts molecules in and out of the pore ({link('10.1063/1.1572463')}), once from an empty pore and once from a full one. The limit is the combined error of the hydration energy, the reading of the plot and the gap between the two starts.

{md(['Framework', 'Half uptake, mg/g', 'Measured at, g/L', 'Simulated at, g/L', 'From empty / full pore', 'HMF binds', 'Allowed factor', 'Largest uptake measured / simulated, mg/g', 'Passes'], rows)}

{end} The simulation code was checked against RASPA2 with formic acid in ZIF-8: {so(all(abs(c['relative_difference']) < 0.05 and c['sigma_apart'] < 2 for c in C), ' and '.join(f"{c['kernel_molecules_per_cell']:.2f} against {c['raspa_mean']:.2f}" for c in C) + ' molecules per cell')} at 700 K, where both programs settle. The first run of this test, on 29 December, gave no answer, because its walks got stuck on completed cages. The sampling was improved, last by letting hotter copies of the pore, up to 700 K, swap states with each walk. The limits were left alone."""


def dft_words(d) -> str:
    """What the verdict on UMA owes to two parts of the DFT energies themselves."""
    share = [100 * r["dft_dispersion_part_kJ_mol"] / r["dft_kJ_mol"] for r in d["rows"]]; bs = [-r["dft_basis_set_error_kJ_mol"] for r in d["rows"]]; raw = lambda k: math.sqrt(sum((r[k] - r["dft_kJ_mol"] - r["dft_basis_set_error_kJ_mol"]) ** 2 for r in d["rows"]) / len(d["rows"])); w, lim = raw("uma_kJ_mol"), d["limit_kJ_mol"]
    return f"**How firm is that?** {so(min(share) > 30 and min(bs) > 0, f'Dispersion makes up {min(share):.0f} to {max(share):.0f}% of the attraction, so the DFT values lean on the empirical D3(BJ) term. The correction for basis-set overlap takes off {min(bs):.0f} to {max(bs):.0f} kJ/mol.')} {so(w > lim, f'Without that correction UMA would differ by {w:.1f} kJ/mol and miss the limit, so the verdict depends on it. The correction was planned before the runs and is the usual one for energies of this kind.') if d['agrees']['links_cut'] else ''}"


def filled_outcome(D) -> tuple:
    """The same test in one line of the table of stages."""
    F = D["filled_pores"]["frameworks"]; each = lambda n, r: f"{n}: half uptake at {r['simulated_half_g_L']['all']:.2g} g/L, measured at {r['measured_half_g_L']:.2g}; a factor of {factor(r['tolerance_total_log10'])} was allowed." if r["converged"] else f"{n}: no answer, the two starts did not meet."
    return ("held" if D["filled_pores"]["validated"] else "failed" if any(r["converged"] and not r["within_tolerance"] for r in F.values()) else "no answer", "Grand canonical simulation of both frameworks from an empty and from a full pore, against the concentration at half of the largest measured uptake", " ".join(each(n, r) for n, r in F.items()))


def uma_words(D) -> str:
    u, d = D["ml_isotherms"]["frameworks"], D["ml_dft"]; e, lim, ok, far = d["rms_difference_kJ_mol"], d["limit_kJ_mol"], d["agrees"]["links_cut"], d["out_of_reach"]; n, z = u["NU-1000"], u["ZIF-8"]; L = "log10_model_over_experiment"; pair = [(n[L], D["validation"]["structures"]["as_measured"][L]), (z[L], D["validation_zif8"]["models"]["this work's charges"][L])]
    H = D["benchmark"]["relaxed_geometries"]; w = next(r for r in H["rows"] if r["name"] == "UiO-66 water"); g = H["rms_difference_kJ_mol"]
    f = lambda x: None if x is None else f"{x:.0f}"; rows = [[r["name"].replace("_", " "), f(r["dft_kJ_mol"]), f(r["uma_kJ_mol"]), f(r["classical_kJ_mol"]), f(r["uma_separate_runs_kJ_mol"])] for r in d["rows"]]; reach = min(v["nearest_framework_atom_A"] for v in far.values()); span = lambda v: f"{min(v):+.0f}" if round(min(v)) == round(max(v)) else f"{min(v):+.0f} to {max(v):+.0f}"
    gap = -z[L] * math.log(10) * GAS * z["T_K"] / 1000; deeper = {k: max(b["lowest_sampled_kJ_mol"] - b["uma_kJ_mol"] for b in x["beyond_reach"]) for k, x in u.items()}; every = [q for x in u.values() for q in x["conformers"]]; soft = sum(q["henry_err"] / q["henry_mol_kg_Pa"] >= 0.3 for q in every); zero = {k: [q["zero_minus_separate_runs_kJ_mol"] for q in x["conformers"]] for k, x in u.items()}; usual = {k: x["with_separate_runs_as_zero"] for k, x in u.items()}
    return f"""### Is UMA useful here?

UMA is Meta's machine-learned energy model. The supplied weights (`{prov.cfg('uma')['weights'].split('/')[-1]}`) match the published file, sit in `opt/uma/` and run on this Mac's graphics processor. Two tests were fixed before it was tried.

**Test 1, uptake: failed.** {so(n[L] > n["tolerance_total_log10"] and z[L] < -z["tolerance_total_log10"], "UMA took the place of the classical energies in the same isotherm calculation. HMF binds far too strongly in NU-1000 and far too weakly in ZIF-8 (table above).")} {so(deeper["NU-1000"] > 0 and 0 < deeper["ZIF-8"] < gap, f"Missed binding sites do not explain it. In ZIF-8, letting HMF settle fully from its best sampled positions gains at most {deeper['ZIF-8']:.0f} kJ/mol, and {gap:.0f} would be needed. In NU-1000 it finds stronger sites than were sampled, which only widens the miss.")}{f" {soft} of the {len(every)} averages (three HMF shapes in two frameworks) had not converged, which counts as a failure by itself." if soft else ""}

**The usual recipe only looks like a pass.** Interaction energies are normally the energy of the pair minus two separate runs. {so(all(x["within_tolerance"] for x in usual.values()), f"That puts UMA inside the limits on both frameworks: HMF binds {off(usual['NU-1000'][L])} in NU-1000 and {off(usual['ZIF-8'][L])} in ZIF-8.")} But the recipe's zero is wrong. {so(min(zero["NU-1000"]) > lim and max(zero["ZIF-8"]) < -lim, f"With every link between HMF and the framework cut, it still gives {span(zero['NU-1000'])} kJ/mol in NU-1000 and {span(zero['ZIF-8'])} in ZIF-8, where the answer must be zero. UMA binds too strongly in the first and too weakly in the second, so both errors happen to push it towards the experiment.")} {so(max(abs(v["separate_runs_kJ_mol"]) for v in far.values()) > lim, f"A molecule placed at least {reach:.0f} Å from any atom of NU-1000 shows the same fault: {span([v['separate_runs_kJ_mol'] for v in far.values()])} kJ/mol for HMF, levulinic acid and water.")} The zero used here is the same set of atoms with those links cut. It was chosen before any comparison with experiment.

**Test 2, energies against DFT: {'passed' if ok else 'failed' if ok is False else 'not finished'}.** The guest was relaxed by UMA in a rigid framework, and its interaction energy was then computed by CP2K at that same geometry (PBE-D3(BJ), corrected for basis-set overlap). All values are in kJ/mol; more negative means stronger binding.

{md(['Framework and guest', 'DFT', 'UMA', 'Classical', 'UMA, usual recipe'], rows)}

{'' if e['uma_kJ_mol'] is None else f"The root-mean-square difference from DFT is {e['uma_kJ_mol']:.1f} kJ/mol for UMA, {e['classical_kJ_mol']:.1f} for the classical model and {e['uma_separate_runs_kJ_mol']:.1f} for UMA by the usual recipe. The limit was {lim} kJ/mol, which is a factor of ten in uptake. These are energies at one geometry each. They are not binding energies, which need three relaxed structures, and they hold no water."}

{'' if e['uma_kJ_mol'] is None else dft_words(d)}

{so(w["published_kJ_mol"] > 50 and w["softer_kJ_mol"] < 0 and w["hydrogen_bond"]["H_to_O_A"] < 2.2, f"**The classical model fails on one hydrogen bond.** In UiO-66, water's oxygen sits {w['hydrogen_bond']['H_to_O_A']:.2f} Å from the hydrogen of a hydroxyl group, a normal distance for such a bond. The classical model gives {w['published_kJ_mol']:+.0f} kJ/mol there, because its published parameter table treats every hydrogen alike and so keeps water away from hydroxyl groups. With DREIDING's own type for hydrogen on oxygen and nitrogen it gives {w['softer_kJ_mol']:+.0f}")}{'.' if g['softer'] is None else f", and the root-mean-square difference over all six geometries goes from {g['published']:.1f} to {g['softer']:.1f} kJ/mol."} This was worked out after the comparison, so it explains the result and does not replace it. {so(all(r["softer_kJ_mol"] == r["published_kJ_mol"] for r in H["rows"] if r["name"].startswith("ZIF-8")), "It does not explain the failed uptake test: ZIF-8 has no such groups, and the model fails there too.")} The computed attraction to water has the same fault, so the ranking counts the softer hydrogen as an error.

**Verdict.** {'UMA cannot predict uptake here. Its energies at the six geometries do agree with DFT within the limit, at a small part of the cost, so it can prepare DFT runs. Whether its geometries agree was not tested.' if ok else 'UMA cannot predict uptake here, and its energies are not close enough to DFT to stand in for it.' if ok is False else 'UMA cannot predict uptake here. Whether it can stand in for DFT is open.'} Nothing from UMA enters the ranking. {so(all(abs(x - y) < min(abs(x), abs(y)) for x, y in pair) and min(pair[0]) > 0 > max(pair[1]), f"UMA and the classical model were built in unrelated ways, yet both bind HMF too strongly in NU-1000 and too weakly in ZIF-8, and they lie closer to each other (factors of {factor(abs(pair[0][0] - pair[0][1]))} and {factor(abs(pair[1][0] - pair[1][1]))}) than to the experiment.")} That suggests the fault lies in what they share: a rigid, dry, nearly empty pore. {so(n[L] * z[L] < 0, "An error in HMF's computed hydration energy cannot be the whole reason, because it would move both frameworks the same way.")} {empty_pore(D)}"""


def empty_pore(D) -> str:
    """What the filled-pore test says about the idea that the empty pore is to blame."""
    how = filled_results(D); rest = "moving linkers and water in the pore have not been tried"
    if D["filled_pores"]["validated"]: return f"The test with filled pores supports the last of these: with HMF in the pores the classical model meets both isotherms. For UMA this stays a guess, and {rest}."
    if set(how.values()) == {"fails"}: return f"The test with filled pores speaks against the last of these: the classical model fails there too. The other two stay a guess, because {rest}."
    return f"The test with filled pores does not settle it: the classical model {' and '.join({'passes': f'passes on {n}', 'fails': f'fails on {n}', 'no answer': f'gives no answer for {n}'}[v] for n, v in how.items())}. The rest stays a guess, because {rest}."


# ---------------------------------------------------------------- benchmark and mechanism

def benchmark(D) -> str:
    b, inv = D["benchmark"], prov.cfg("findings")["investigations"]; rows = []; feed = {A: "acidic", B: "neutral"}; over = [c for c in b["capacity"] if c["exceeds"]]
    for s in (A, B):
        for k, t in (("original", "named in the brief"), ("enlarged", "with the supplied papers")):
            r = b["recall"][s][k]; n = r["now"]; rows.append([feed[s], t, f"{r['as_first_run']['kept']} of {n['of']}", f"{n['kept']} of {n['of']}", f"{100 * n['interval_95'][0]:.0f} to {100 * n['interval_95'][1]:.0f}%", names(n["lost"]) if n["lost"] else "none"])
    x = so(len(over) == 1 and over[0]["name"] == "UiO-67-2AS(10)", over[0]["name"]); r = b["stability_pass_rate"][A]
    return f"""## Does the screen keep the MOFs known to take up HMF?

Only {b['coverage']['in_database']} of the {b['coverage']['of']} MOFs with published HMF data are in the database, so the scores below rest on two to four frameworks. **A benchmark this small cannot support a claim about thousands of frameworks.**

{md(['Feed', 'Benchmark set', 'Kept on the first run', 'Kept now', '95% limits', 'Still rejected'], rows)}

Every rejected framework was looked into:

""" + "\n".join(f"- **{n}, {feed[s]} feed.** {t.strip()}" for n, v in inv.items() for s, t in v.items()) + f"""

- **Precision is `None`.** {b['precision_reason']} Activated carbon, the negative control, is not a framework and was never screened; by uptake alone it would come first (see the ranking above).
- **Capacity check.** No published uptake exceeds what the pores can hold, with one exception: {x} is published at up to {n0(over[0]['largest_uptake_mg_g'])} mg/g while its own pore volume holds about {n0(max(over[0]['pores_hold_mg_g']))} mg/g of liquid HMF. The figure is kept as published and ranks nothing.
- **Stability gate.** In the acidic feed {100 * r['database']:.0f}% of the database passes it and {round(r['benchmark'] * r['benchmark_n'])} of {r['benchmark_n']} benchmark frameworks do. The numbers are too small to show a difference.
- The benchmark with DOIs, conditions and fitted constants: [benchmark.csv](benchmark.csv)."""


def mechanism(D) -> str:
    ch, up = D["channels"]["frameworks"], D["literature"]["uptake_at_feed"]; rows = []; hy = D["benchmark"]["hydrophobicity"]; al, zn = hy["aluminium_carboxylates"], hy["zinc_azolates"]; T = {b["name"]: b for b in prov.cfg("benchmark")["frameworks"] if b.get("coreid")}
    q = {"UiO-66": "195, beside three other solutes", "HKUST-1": "148 to 243, beside one other solute"}
    for n, b in T.items():
        c = ch[b["coreid"]]; u = up[n]; f = c["confinement"]; o = c["overlap_allowed"]; rows.append([n, span(dict(low_mg_g=u["low"], high_mg_g=u["high"])) + " at 5.02 g/L" if u["low"] else q[n], f"{c['pi_stacking']['stackable_faces']} ({o['stackable_faces']}) of {2 * c['pi_stacking']['rings']}", f"{channels.donors(c)} ({o['donors']}) of {c['hbond_framework_donor']['donors']}", f"{c['hbond_framework_acceptor']['reached']} ({o['acceptors']}) of {c['hbond_framework_acceptor']['acceptors']}", f"1 in {n0(1 / f['insertion_fraction'])}" if f["insertion_fraction"] else "none found", f"{100 * f['mean_buried_surface_fraction']:.0f}%" if f["mean_buried_surface_fraction"] is not None else None])
    am = {k: [c["amine"][k] for c in ch.values() if c["amine"][k]["n"]] for k in ("primary", "secondary", "tertiary")}; none = [n for n, b in T.items() if not ch[b["coreid"]]["any_specific_contact"]]; soft = {n: ch[b["coreid"]]["overlap_allowed"] for n, b in T.items()}; G = {r["name"]: r for r in D["benchmark"]["relaxed_geometries"]["rows"]}; hu, hz = G["UiO-66 HMF"], G["ZIF-8 HMF"]; z = [r["hydroxyl_to_ring"] for n, r in G.items() if n.startswith("ZIF-8")]; tot = D["channels"]["summary"]
    return f"""## What holds HMF in the pores?

HMF was placed against every ring, donor, acceptor and metal of each framework. A contact was counted only if no other two atoms came closer than their van der Waals radii. The number in brackets allows overlaps of up to 0.4 Å, the overlap from which checks of protein structures count a clash ({link('10.1006/jmbi.1998.2400')}, abstract from PubMed).

{md(['Framework', 'Published HMF uptake, mg/g', 'Ring faces HMF can stack on', 'Donors it reaches', 'Acceptors it reaches', 'Random placements that fit', 'HMF surface covered'], rows)}

The search's other settings matter little: changing them one at a time changed a yes-or-no contact in at most {max(len(r['changed']) for r in D['channels_sensitivity']['rows'])} of the {D['channels_sensitivity']['rows'][0]['frameworks']} frameworks tried.

- **These contacts do not explain uptake.** {so(set(none) == {'ZIF-8', 'UiO-66'} and not soft['ZIF-8']['any_specific_contact'] and up['ZIF-8']['low'] > up['NU-1000']['high'], 'ZIF-8 takes up more HMF than NU-1000 and offers it none of them, even with overlaps allowed.')} {so(soft['UiO-66']['any_specific_contact'], 'UiO-66 offers none under the strict rule and several with small overlaps.')} The rigid pore openings of both are narrower than HMF; published work shows such molecules getting in because the linkers move, which a rigid crystal does not show.
- **The search has two blind spots,** which showed when UMA relaxed HMF in the same rigid crystals. {so(hu['hydrogen_bond']['H_to_O_A'] < 2.5 and hu['hydrogen_bond']['angle_deg'] > 150 and hu['largest_overlap_A'] < 0.4, f"The strict rule misses contacts under slight strain: in UiO-66, HMF's hydroxyl oxygen accepts a hydrogen bond from the metal node ({hu['hydrogen_bond']['H_to_O_A']:.2f} Å, {hu['hydrogen_bond']['angle_deg']:.0f}°), with other atoms up to {hu['largest_overlap_A']:.2f} Å inside their radii.")} {so(all(r['H_to_centre_A'] < 2.6 and r['off_axis_deg'] < 40 for r in z), f"And it does not look for an O-H group that points at the face of a ring. In ZIF-8, HMF, levulinic acid and water all do that, {min(r['H_to_centre_A'] for r in z):.1f} to {max(r['H_to_centre_A'] for r in z):.1f} Å from the ring's centre, so that contact does not tell them apart.")} These are computed structures, not observations.{'' if None in (hu['dft_kJ_mol'], hz['dft_kJ_mol']) else ' ' + so(hu['dft_kJ_mol'] < -40 and hz['dft_kJ_mol'] < -40, f"DFT finds HMF strongly bound at both positions ({hu['dft_kJ_mol']:.0f} kJ/mol in UiO-66, {hz['dft_kJ_mol']:.0f} in ZIF-8).")}
- **A zero therefore means that nothing fits without strain,** not that there is no contact. {so(tot['no_specific_contact_if_overlap'] < tot['no_specific_contact'], f"With overlaps allowed, the frameworks without any of these contacts fall from {tot['no_specific_contact']} to {tot['no_specific_contact_if_overlap']} of {tot['placed']}.")} The strict count was fixed before any result was known, so it still forms the tiers; the other one is counted as an error.
- **Hydrophobicity is contested.** {so(zn['order_reproduced'], f"The more hydrophobic ZIF-8 takes up more HMF than ZIF-90, and the computed water affinity has the same order (ZIF-90 {zn['ratio_zif90_to_zif8'][0]:.1f} to {zn['ratio_zif90_to_zif8'][1]:.1f} times higher, depending on how its distorted crystal structure is repaired).")} {so(al['spearman'] < 0 and al['p'] > 0.05, f"Across five aluminium frameworks from one laboratory there is no such trend (rank correlation {al['spearman']:.1f}, p = {al['p']:.2f}).")} It is one of the four measures behind the tiers and excludes nothing.
- **Amines.** Of {len(ch)} frameworks checked, {len(am['primary'])} carry primary amines, {len(am['secondary'])} secondary and {len(am['tertiary'])} tertiary. HMF's aldehyde carbon can reach the nitrogen in {sum(any([a['aldehyde_carbon_reaches']]) for a in am['primary'])}, {sum(any([a['aldehyde_carbon_reaches']]) for a in am['secondary'])} and {sum(any([a['aldehyde_carbon_reaches']]) for a in am['tertiary'])} of them.

### Does HMF form a bond with amine groups?

This is not assumed either way. HMF and amino acids form Schiff bases reversibly in heated model mixtures, with secondary amines as well as primary ones ({link('10.1021/jf200735c')}, abstract from PubMed). No equilibrium constant in water was found, so it stays `None`. Without it, a reaction barrier would say nothing about how much HMF is bound. In the acidic feed most amine groups carry a proton, which works against the bond.

**The test that would decide it** (designed here, not run; it needs a laboratory): take one framework with primary, with tertiary and with no amine groups, and measure HMF uptake on each at pH 7 and at pH 2.2. A tertiary amine can accept a hydrogen bond or carry a charge but cannot form a neutral imine, so it is the control; a secondary amine is not. A bond would show as clearly higher uptake on the primary amine only, a C=N band in the infrared spectrum, and HMF that ethanol does not wash out."""


# ---------------------------------------------------------------- decisions, gaps and checks

def decisions(D, R) -> str:
    c, u, d = D["sanity"]["summary"]["verdict"], D["ml_isotherms"], D["ml_dft"]; ev = D["stability"]["calls"][A]; un = rank.untested(R[A]["supported"])
    rows = [["Structures", "Go", f"{n0(c['pass'])} of {n0(sum(c.values()))} entries are usable. Coordinated water has been stripped from many, which leaves their metals bare; those carry a flag."],
            ["Pore size", "Go, with a band", f"UiO-66 was wrongly rejected at first. {n0(D['geometry']['counts']['band'])} entries sit in the uncertain band and pass with a flag."],
            ["Stability", "Go, with care", f"For the acidic feed {n0(ev['unknown'])} of {n0(sum(ev.values()))} entries have no evidence at all, and most calls rest on the class of metal and linker."],
            ["Contacts and hydrophobicity", "Go as a sorting aid, no-go as a prediction", "They do not explain the uptake of the frameworks that were measured."],
            ["Classical simulation", "**No-go**" if not D["filled_pores"]["validated"] else "**No-go for predictions, go for a test on mixtures**", "It misses the first slope of both measured isotherms. " + filled_short(D)],
            ["UMA", "**No-go for uptake**", so(not u["validated"], "It misses the same test. " + uma_dft_short(d))],
            ["Simulated competition", "**No-go**", "It needs a model that passes. The inputs are ready." if not D["filled_pores"]["validated"] else "The model has been shown right for HMF alone only. The inputs are ready; the first run belongs on a framework with a measured selectivity."],
            ["DFT binding energies", "Not run", f"Inputs for {names(f'`{k}`' for k in D['dft']['frameworks'])} are ready. The three relaxations per framework would take days on this computer."],
            ["Benchmark", "Inconclusive", f"{D['benchmark']['coverage']['in_database']} frameworks are too few to validate a screen."],
            ["Choosing a MOF for the acidic feed", "**No-go**", "No framework has the evidence."],
            ["Laboratory tests on the named frameworks", "**Go**", f"Three measured frameworks and a first tier of {sum(r['tier'] == 1 for r in un)} untested ones, in the order given at the top."]]
    return "## Go or no-go at each milestone\n\n" + md(["Milestone", "Decision", "Why"], rows)


def uma_dft_short(d) -> str:
    e, ok = d["rms_difference_kJ_mol"], d["agrees"]["links_cut"]
    return "Its comparison with DFT is not finished." if e["uma_kJ_mol"] is None else f"Its energies differ from DFT by {e['uma_kJ_mol']:.1f} kJ/mol (root mean square); the limit is {d['limit_kJ_mol']}."


def gaps(D) -> str:
    h = D["henry"]; k = D["dft"]["frameworks"]; first = next(iter(k)) if k else None; hs = h["summary"]
    rows = [["HMF uptake of every untested framework", "No model reproduces the measured isotherms from the empty to the filled pore", "An isotherm in water; or a model that passes `bin/run.py validate`, `bin/run.py validate zif8` and `bin/run.py filled`"],
            ["HMF against levulinic and formic acid for every ranked framework", "Not published; not simulated for the same reason", "One uptake measurement in the full feed; or, once a model passes, the command in `results/competition.json`"],
            ["Selectivity over glucose, fructose and furfural by simulation", "As above, and no molecular models of the sugars or of furfural were built", "Models for them in `src/hmfscreen/guests.py`, then the same run"],
            ["Relaxed binding energies", "Time: three relaxations per framework", f"The commands in `results/dft.json`, for example for `{first}`"],
            ["Equilibrium constant of HMF with amine groups in water", "Not found in the literature. A computed value would first need a test against measured ones", "A titration of HMF with the amine linker at the feed's pH, followed by NMR or ultraviolet absorption"],
            ["Capacity over cycles for every ranked framework", "Not published", "Five uptake and ethanol cycles"],
            ["Uptake rate of HMF on NU-1000", "Not published", "Uptake against time in a stirred vessel"],
            [f"Water affinity of {hs['no_parameters']} frameworks", "The force field has no parameters for their atoms, mostly rare earths and iodine", "A force field that covers them, added in `data/forcefield/`"],
            ["Water affinity of ZIF-93", D["zifs"]["zif93_reason"], "The CSD file, then `bin/run.py zifs`"],
            ["Measured water solubility and octanol-water partition of HMF", "No primary measurement was found. The figures in circulation are computed", "A shake-flask measurement, or the IUPAC-NIST solubility series"],
            ["Precision of the screen", "No published non-performer is in the database", "HMF uptake measured on frameworks that the screen rejects"]]
    return "## What is `None`, and what would fill it\n\n" + md(["Quantity", "Why it is `None`", "What would produce it"], rows)


def reexecution() -> dict:
    """Stages run again with the same code, settings and data, and what differed. An earlier result that moved in between can only add differences. This file is written after every stage, so it is read but not hashed."""
    p = prov.ROOT / "results/reexecution.json"; rec = json.loads(p.read_text())["output"] if p.exists() else {}; same = {k: x for k, v in rec.items() if k != "report" for x in [next((x for x in reversed(v) if x["compared"] and all(i.startswith("results/") for i in x["inputs_changed"])), None)] if x}
    return dict(stages=len(same), of=len(ORDER) - 1, values=sum(x["compared"]["values"] for x in same.values()), differ={k: x["compared"] for k, x in same.items() if x["compared"]["different"]})


def verification(D) -> list:
    """What each stage claims, how it was tested, what would falsify it, and what happened."""
    G = identity.groups(); same = lambda a, b: tuple(G[ID[a]]) == tuple(G[ID[b]]); t, s, l, c, u, d, m = D["target"], D["sources"], D["literature"]["checks"], D["channels"]["frameworks"], D["ml_isotherms"]["frameworks"], D["ml_dft"], D["torsions"]
    n, z, q = D["validation"]["structures"]["as_measured"], D["validation_zif8"]["models"]["this work's charges"], D["charges"]["summary"]; hy = D["benchmark"]["hydrophobicity"]; al = hy["aluminium_carboxylates"]; p = D["competition"]["pH_lever"]; r = D["benchmark"]["stability_pass_rate"][A]; g = D["geometry_reexecution"]; e = d["rms_difference_kJ_mol"]; x = reexecution(); over = next(k for k in D["benchmark"]["capacity"] if k["exceeds"]); far = max(abs(v["separate_runs_kJ_mol"]) for v in d["out_of_reach"].values())
    O = {"s0_target": ("held", "The PubChem structure was rebuilt and compared; the ring's flatness was compared with its thermal motion", so(t["round_trip"]["matches"] and t["furan_planar"], f"The identifier matches. The ring is flat to {t['furan_max_out_of_plane_A']:.3f} Å, against {t['furan_thermal_amplitude']['amplitude_A']:.3f} Å of thermal motion.")),
         "s0b_sources": ("held", "Every printed number was searched for in its paper's text", so(not s["missing"] and not s["wrong_hash"], f"{s['found']} of {s['printed_values']} values found in {s['files']} files. {s['not_checkable_as_text']} values stand inside figures and could not be checked this way.")),
         "s0c_literature": ("held", "Factors and fit constants were worked out again and compared with those the papers print", so(all(k["agrees"] is not False for k in l) and sum(k["agrees"] is None for k in l) == 4, f"All {sum(k['agrees'] is True for k in l)} that can be checked agree. The BD-11 paper disagrees with itself: its printed factors are {min(k['printed'] / k['worked_out'] for k in l if k['agrees'] is None):.1f} to {max(k['printed'] / k['worked_out'] for k in l if k['agrees'] is None):.1f} times those of its own isotherm fit.")),
         "s1_sanity": ("failed", "Formula, charge and distances of every entry; NU-1000 against its original crystal structure", f"The database's solvent removal took {D['node']['added_oxygens']} node oxygens per cell out of NU-1000, and it still passed. {D['sanity']['summary']['verdict']['fail']} other entries were rejected."),
         "s1b_mofchecker": ("held", "MOFChecker on the entries that pass the pore check", so(D["mofchecker"]["summary"]["fail"] < 5, f"{D['mofchecker']['summary']['fail']} of {sum(D['mofchecker']['summary'].values())} failed, and it is not a benchmark framework.")),
         "s1c_identity": ("held", "Known copies and known different frameworks were compared", so(same("ZIF-8", "ZIF-8 copy") and not same("UiO-66", "UiO-67") and len(G[ID["NU-1000"]]) == 3, "ZIF-8's two entries match, and so do NU-1000's three. UiO-66 and UiO-67 are told apart.")),
         "s2_geometry": ("failed, then corrected", "Verdicts on frameworks with published HMF uptake; pore sizes computed again with Zeo++", f"UiO-66 was rejected at 4.08 Å against 4.14 Å although it takes up 195 mg/g. It now passes on published evidence that larger molecules get in. {g['agree']} of {g['n']} recomputed pore sizes equal the database's."),
         "s3_stability": ("not failed; weak test", "Pass rates of the benchmark and the database; published tests of frameworks called stable", f"{100 * r['database']:.0f}% of the database and {round(r['benchmark'] * r['benchmark_n'])} of {r['benchmark_n']} benchmark frameworks pass in acid. One call, UiO-66 near pH 7, was wrong at first: the test had been made in phosphate."),
         "s4_channels": ("not failed as written, but incomplete", "Contacts of the benchmark frameworks, and HMF relaxed by UMA in two of them", so(c[ID["UiO-66"]]["any_channel"] and not c[ID["UiO-66"]]["any_specific_contact"] and not c[ID["ZIF-8"]]["any_specific_contact"] and next(k for k in D["benchmark"]["relaxed_geometries"]["rows"] if k["name"] == "UiO-66 HMF")["hydrogen_bond"], "Under the strict rule UiO-66 and ZIF-8 have no specific contact with HMF. Both have room for it, and only that keeps the claim from failing. But UMA's relaxed structures show a hydrogen bond in UiO-66 and an O-H group pointing at a ring in ZIF-8, and the search finds neither. UiO-66 also scored zero for room until the search was lengthened.")),
         "s4_packing": ("failed on one published value", "Largest published uptake against the pore volume filled with liquid HMF", f"{over['name']}: {n0(over['largest_uptake_mg_g'])} mg/g published, {n0(max(over['pores_hold_mg_g']))} possible. The published value is the likelier error. The other {len(D['benchmark']['capacity']) - 1} stay below."),
         "s4b_hydrophobicity": ("mixed", "Two published series, each from one laboratory", f"ZIF-8 and ZIF-90 follow the claim. Five aluminium frameworks do not (rank correlation {al['spearman']:.1f}, p = {al['p']:.2f})."),
         "s5_charges": ("failed", "Water affinity with two charge methods", so(q["median_abs_log10_ratio"] > 0.5 and q["kendall_tau"] < 0.5, f"The two differ by a factor of {10 ** q['median_abs_log10_ratio']:.0f} in the median framework and order the frameworks differently (Kendall tau {q['kendall_tau']:.2f}, {q['compared']} compared). The ranking is given with both.")),
         "s6a_rigid_guest": ("failed", "Energy barriers for turning HMF's single bonds", so(not m["ring to hydroxymethyl"]["rigid"], f"The aldehyde is stiff ({m['ring to aldehyde']['barrier_dft_kJ_mol']:.0f} kJ/mol). The hydroxymethyl group ({m['ring to hydroxymethyl']['barrier_dft_kJ_mol']:.0f}) and its hydroxyl ({m['hydroxymethyl to hydroxyl']['barrier_dft_kJ_mol']:.0f}) turn freely.")),
         "s6_force_field": ("failed", "Modelled against measured isotherm slope, NU-1000", so(not n["within_tolerance"], f"HMF binds {off(n['log10_model_over_experiment'])}; a factor of {factor(n['tolerance_total_log10'])} was allowed.")),
         "s6b_second_isotherm": ("failed", "The same on ZIF-8", so(not z["within_tolerance"], f"HMF binds {off(z['log10_model_over_experiment'])}; a factor of {factor(z['tolerance_total_log10'])} was allowed.")),
         "s6e_filled_pores": filled_outcome(D),
         "s6c_ml_isotherms": ("failed", "UMA on the same two isotherms", so(not D["ml_isotherms"]["validated"], f"HMF binds {off(u['NU-1000']['log10_model_over_experiment'])} in NU-1000 and {off(u['ZIF-8']['log10_model_over_experiment'])} in ZIF-8.") + so(all(k["with_separate_runs_as_zero"]["within_tolerance"] for k in u.values()), " By the usual recipe it falls inside both limits, but only through a false zero.")),
         "s6d_ml_against_dft": ({True: "held", False: "failed", None: "not finished"}[d["agrees"]["links_cut"]], "UMA against counterpoise-corrected CP2K energies at six geometries, and for a molecule out of reach", ("" if e["uma_kJ_mol"] is None else f"Root-mean-square difference {e['uma_kJ_mol']:.1f} kJ/mol (classical model {e['classical_kJ_mol']:.1f}); the limit is {d['limit_kJ_mol']}. ") + f"By the usual recipe {'the difference is ' + format(e['uma_separate_runs_kJ_mol'], '.1f') + ' kJ/mol and ' if e['uma_kJ_mol'] is not None else ''}a molecule out of reach is given up to {far:.0f} kJ/mol, which fails."),
         "s7_competition": ("not tested", "Needs a validated model", "No mixture was simulated. RASPA accepts the input files."),
         "s7_ph": ("held on one polymer", "The one mixture published on both sides of the acid's pKa", so(p["rises_for_the_acids"], f"The factor over levulinic acid rises from {p['measured']['alpha']['levulinic_acid'][0]} to {p['measured']['alpha']['levulinic_acid'][1]}. No MOF has been tested.")),
         "s8_dft": ("not tested", "Needs three relaxed calculations per framework", so(not D["dft"]["finished"], f"Inputs for {len(D['dft']['frameworks'])} frameworks are written and checked. Nothing has been relaxed.")),
         "s9_benchmark": ("failed, then corrected", "Verdicts on every published HMF adsorber in the database", "UiO-66 was rejected against its own publication, and that was corrected. ZIF-8 and HKUST-1 are still rejected in acid, on evidence that they break down."),
         "s10_report": ("held", "The report is built only from records that match their inputs", "Any sentence the records do not support stops the build."),
         "s11_reexecution": ("held" if x["stages"] and not x["differ"] else "mixed" if x["stages"] else "not tested", "Every stage run again with the same code, settings and data, and compared number by number", f"{x['stages']} of {x['of']} stages and {n0(x['values'])} values compared. " + ("No value differs." if not x["differ"] else "Differences: " + "; ".join(f"{k}, {v['different']} of {n0(v['values'])} values, at most {100 * v['largest_relative_change']:.2g}%" for k, v in x["differ"].items()) + "."))}
    S = prov.cfg("stages")
    if miss := set(S) ^ set(O): raise ValueError(f"stages without an outcome, or the reverse: {miss}")
    return [dict(stage=k, claim=v["claim"], how_it_was_tested=O[k][1], falsified_if=v["falsified_if"].strip(), outcome=O[k][0], what_was_found=O[k][2]) for k, v in S.items()]


def closing(D, checks) -> str:
    F, S = prov.cfg("findings")["corrections"], prov.cfg("sources"); a = D["stability"]["evidence"][A]; low = D["torsions"]["ring to hydroxymethyl"]["barrier_in_kT"]; k = D["henry"]["soft_hydrogen"]["summary"]
    return "## Stage by stage: claims, tests and outcomes\n\n" + md(["Stage", "Claim", "How it was tested", "Outcome", "What was found"], [[f"`{c['stage']}`", c["claim"], c["how_it_was_tested"], f"**{c['outcome']}**", c["what_was_found"]] for c in checks]) + f"""

What would falsify each claim was written down before the stage ran, except where `config/stages.yaml` says otherwise. The wording is in [verification.csv](verification.csv).

## Corrections

{len(F)} statements or numbers were found wrong along the way and corrected. Each is listed with what it was, what it is now and what it changed.

""" + "\n".join(f"- **{f['what']}.** Was: {str(f['was']).rstrip('.')}. Now: {str(f['now']).rstrip('.')}. Effect: {str(f['effect']).rstrip('.')}." for f in F) + f"""

## Where the literature disagrees

- **Aluminium frameworks in acid.** MIL-53(Al)-TDC partly decomposes within a day at pH 1 ({link('10.1039/c8ta04407d')}, full text), while MIL-53(Al)-BPDC is reported stable from pH 2 ({link('10.1039/c7nr06019j')}, abstract). The whole class is called contested.
- **Zirconium frameworks near neutral pH.** UiO-66 decomposes in common buffers ({link('10.1039/d0qi00973c')}, abstract) but kept working for two days in unbuffered water ({link('10.1038/srep16613')}, full text). It is called contested at pH 7.
- **HKUST-1 in water.** It is reported both as unstable ({link('10.3390/membranes11030207')}, abstract) and as unchanged after 12 hours ({link('10.1039/d1ra00942g')}, search summary).
- **Hydrophobicity.** The ZIF series supports it as the main cause of HMF uptake, and the aluminium series does not.
- **Amine groups.** The one amine framework with published HMF uptake is reported to hold about ten times what its pores have room for. Whether amines bind HMF by a chemical bond is not settled.
- **Charges of the atoms.** Two accepted methods put the frameworks in a different order of hydrophobicity.

## Limits

- **One feed.** All conclusions are for the composition at the top. More levulinic acid makes the separation harder.
- **Isotherms in plain water.** No ranked framework has been measured in acid or beside the feed's other solutes.
- **Database.** The rankings of this report cover the openly released part of CoRE MOF 2024. ZIF-90 and ZIF-93 are not in it and were judged on their papers alone. The screen of all supplied files covers more, but most of those files do not say which paper they come from.
- **Stability.** {n0(a['metal_linker_class'])} of {n0(sum(a.values()))} calls for the acidic feed rest on the class of metal and linker and {n0(a['none'])} entries have no evidence. {n0(a['this_framework'])} entries were tested themselves.
- **Water near O-H and N-H groups.** The published force field keeps water too far from them. {so(k["median_log10_ratio"] > 0, f"In the {k['compared']} frameworks with such groups where both values are settled, a softer hydrogen raises the computed attraction to water {10 ** k['median_log10_ratio']:.1f} times in the median one and up to {10 ** k['largest_log10_ratio']:.0f} times (`{k['largest_in']}`).")} The ranking uses the published force field and counts the difference as an error.
- **Rigid crystals.** Pores were taken as they are in the crystal. Frameworks that breathe or whose linkers turn can behave differently in water.
- **Rigid HMF.** Three fixed shapes stand in for a molecule whose hydroxymethyl group turns at a cost of only {low:.1f} times the thermal energy.
- **Papers.** Five of the {len({v['doi'] for v in S.values()})} supplied papers came as supporting information only, so what their main text says about pH, cycles or selectivity may be missing here.

## How to reproduce it

```
.venv/bin/python bin/run.py all                 # runs every stage whose inputs have changed
.venv/bin/python bin/run.py all --force         # runs them all again and compares every number
.venv/bin/python bin/run.py reparse             # reads the kept raw outputs again, runs nothing
.venv/bin/python bin/run.py sources FOLDER      # checks the copied values against the supplied papers
```

`README.md` lists the stages, the tools and what is not included. Every file in `results/` names its command, tool version, input hashes and what would falsify it.

## Sources

Supplied papers: """ + "; ".join(f"{link(d)} ({ACCESS[next(v['access'] for v in S.values() if v['doi'] == d)]})" for d in dict.fromkeys(v["doi"] for v in S.values())) + """.

Abstracts used for stability and flexibility came from PubMed and OpenAlex; each statement carries the DOI of its paper and says how much of it was read. The database is CoRE MOF 2024. Structures of HMF and the acids came from PubChem.
"""


def write(D, R, checks) -> str:
    text = "\n\n".join([answer(D, R), acidic(D, R), neutral(D, R), excluded(D), wider(D), selectivity(D), kinetics(D), regeneration(D), simulation(D), benchmark(D), mechanism(D), decisions(D, R), gaps(D), closing(D, checks)])
    text = re.sub(r"\n{3,}", "\n\n", text)
    for a, b in ((r"(\d) A(?=[\s,.;:)]|$)", r"\1 Å"), (r"(\d) C(?=[\s,.;:)]|$)", r"\1 °C"), (r"\bcm3\b", "cm³")): text = re.sub(a, b, text, flags=re.M)          # the tables in config/ are plain ASCII
    return text
