"""bin/run.py screen FOLDER: every MOF under a folder through the same checks, cheapest first, then a ranking of those that pass.

    bin/run.py screen FOLDER                inventory, pilot of 20 structures, quality gate, then everything, then the heavy queue
    bin/run.py screen FOLDER --pilot-only   stop after the pilot and its gate
    bin/run.py screen FOLDER --full         the same as the plain command; resumes a run that was stopped
    bin/run.py screen FOLDER --export ID..  write the cleaned CIFs and the full record of single structures from a finished run
    options: --out DIR   --workers N   --heavy-hours H (how long the heavy queue may run; 0 leaves it queued)

Everything goes to results/screen/<name>/. A run that was stopped picks up where it left off; a changed file, setting or
piece of code has only its own results computed again.
"""
from __future__ import annotations
import argparse, csv, hashlib, random, re, time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import ase, gemmi, numpy as np
from .. import channels, framework, guests, henry, identity, packing, prov, raspa, sampling, stability, widom
from . import balance, clean, discover, ends, eqeq, evidence, feed, grip, heavy, hold, insert, ions, judge, lattice, loose, nets, order, papers, pores, props, settle, skeleton, store, warn
from .settings import cfg, key, limit, say

CLEAN_FACTS = ("reason", "unreadable", "not_assessed", "n", "elements", "formula", "metals", "rank", "nets", "defects", "charge", "linkages", "open_metals", "coordinated", "hydrogens_missing", "carboxylate_oxygens_per_metal", "signature", "core", "flags", "cid", "n_calc", "volume")


def keys() -> dict:
    """What every stored result depends on besides the structure itself."""
    hmf = prov.sha256(prov.ROOT / "results/target.json"); z = prov.sha256(pores.ZEO); g = prov.sha256(prov.ROOT / "results/guests.json"); over = [channels.TH[k] for k in ("contact_overlap", "contact_overlap_soft", "probe_radius")]
    k = dict(clean=key(clean, framework, identity.signature, limit("shortest_bond"), gemmi.__version__)); k["ions"] = key(ions, balance, k["clean"])          # clean: files whose first cleaning stands; ions: files that got a second look
    k["skeleton"] = key(skeleton, clean, framework, limit("shortest_bond")); k["balance"] = key(balance, clean, framework); k["ends"] = key(ends, ions.straight, balance, clean, framework, nets, identity.signature); k["loose"] = key(loose.look, loose.room, loose.takes, loose.open_side, loose.spots, loose.highest, loose.top, loose.least, loose.states, loose.HIGH, loose.LOW, loose.FREE, loose.OXO, balance, clean, framework); k["bare"] = key(balance.places, balance.FLAT, clean, framework); k["bare_oxygens"] = key("one oxygen atom that only metals hold", clean, framework)
    k["opening"] = key(pores.opening, pores.settle, pores.diameters, pores.careful, pores.hide, pores.zeo, z, limit("zeo_shortcuts"), limit("pore_review_margin")["value_A"], hmf)
    k["fit"] = key(pores.fit, pores.place, pores.search, pores.SRC, limit("placement"), hmf, over)
    k["net"] = key(nets, clean, framework, identity.signature); k["rings"] = key(stability.azoles, clean, framework); k["hold"] = key(hold, clean, framework, ase.__version__); k["grip"] = key(grip, clean, framework)
    k["geometry"] = key(props.geometry, pores.careful, pores.hide, pores.zeo, z, cfg()["probe_nitrogen_A"], cfg()["zeo_samples"])
    k["contacts"] = key(props.contacts, warn.acid_groups, channels, framework, hmf, channels.TH)
    k["room"] = key(props.room, packing, packing.SRC, hmf); k["without_metal"] = key(warn.without_metal, clean, framework); k["on_metals"] = key(warn.on_metals, warn.GASES, warn.ENERGETIC, clean, framework); k["heavy_size"] = key(heavy.size, heavy.box, heavy.grid_points, heavy.limits()["widest_image_A"])
    k["acid"] = key(props.acid, props.covered, pores.search, pores.SRC, g, over, props.WANT, props.MOST)
    k["pacman"] = key(props.charge, prov.ROOT / "bin/pacman_run.py", cfg()["pacman_seed"]); k["eqeq"] = key(eqeq, eqeq.SRC, *eqeq.TABLES)
    w = key(props.water, props.lj, props.UFF, insert, insert.SRC, widom, widom.SRC, raspa.framework_lj, raspa.spce, henry.SHORT, henry.LONG, props.T); k["water"] = key(w, k["pacman"], g); k["water_eqeq"] = key(w, k["eqeq"])
    for s in ("water", "water_eqeq"): k[f"{s}_sites"] = key(settle, sampling, sampling.SRC, k[s])
    return k


def per_cell(q, cells) -> dict:
    """The counts of a charge balance for a cell that holds the calculated one several times."""
    return {k: [n * cells for n in v] if k == "reachable" else v * cells if k in ("metal_charge_required", "bare_oxygens", "surplus_charge", "protons_missing_at_least", "undetermined_fragments") else v for k, v in q.items()}


def like_zinc_oxide(c) -> bool:
    """Do the bonds fit Zn4O(RCO2)6 while the balance, which stays open, does not say how many bare oxygens there are?"""
    q, n = c.get("charge") or {}, c.get("metals") or {}
    return "verdict" in q and "bare_oxygens" not in q and set(n) == {"Zn"} and stability.zinc_oxide(c["linkages"], ["Zn"] * n["Zn"], dict(bare_oxygens=n["Zn"] / 4))


# ---- work done in other processes; each opens the store for itself
def do_clean(path) -> dict:
    try: d = ions.process(Path(path).read_bytes(), "cleaned")
    except clean.Unreadable as e: return dict(unreadable=str(e))
    full = d.pop("calc"); text = full or d["cif"]; d["cid"] = "S" + hashlib.sha256(text.encode()).hexdigest()[:15]; d["as_in_file"] = d["cif"] if full else None; d["cif"] = text; return d


def do_skeleton(job): return skeleton.check(store.reader(job[0]).cif(job[1]))
def do_balance(job): return balance.structure(store.reader(job[0]).cif(job[1]))
def do_ends(job): return ends.look(store.reader(job[0]).cif(job[1]))
def do_loose(job): return loose.look(store.reader(job[0]).cif(job[1]))
def do_bare_oxygens(job): f = pores.load(store.reader(job[0]).cif(job[1])); return dict(bare_oxygens=sum(len(c) == 1 and f.sym[next(iter(c))] == "O" for c in f.fragments))
def do_bare(job): f = pores.load(store.reader(job[0]).cif(job[1])); return dict(metals=dict(Counter(str(f.sym[m]) for m in balance.places(f))), of=int(f.metal.sum()))
def do_opening(job): return pores.opening(store.reader(job[0]).cif(job[1]))
def do_diameters(job): return pores.diameters(store.reader(job[0]).cif(job[1]), "full")
def do_net(job): return nets.framework(store.reader(job[0]).cif(job[1]))
def do_fit(job): return pores.fit(store.reader(job[0]).cif(job[1]))
def do_hold(job): return hold.parts(store.reader(job[0]).cif(job[1]))
def do_grip(job): return grip.look(store.reader(job[0]).cif(job[1]))
def do_rings(job): return dict(rings=stability.azoles(pores.load(store.reader(job[0]).cif(job[1]))))
def do_geometry(job): return props.geometry(store.reader(job[0]).cif(job[1]))
def do_contacts(job): return props.contacts(store.reader(job[0]).cif(job[1]))
def do_room(job): return props.room(store.reader(job[0]).cif(job[1]))
def do_without_metal(job): return warn.without_metal(store.reader(job[0]).cif(job[1]))
def do_on_metals(job): return warn.on_metals(store.reader(job[0]).cif(job[1]))
def do_heavy_size(job): return heavy.size(store.reader(job[0]).cif(job[1]))
def do_acid(job): return props.acid(store.reader(job[0]).cif(job[1]))


def do_water(job):
    db, cid, which = job; st = store.reader(db); q = st.get(which, cid)
    return dict(not_assessed=f"no charges: {q.get('not_assessed')}") if "q" not in q else props.water((st.cif(cid), q["q"], which == "pacman"))


def do_settle(job): db, cid, which = job; st = store.reader(db); return settle.water((st.cif(cid), st.get(which, cid)["q"]))
def do_eqeq(job): return eqeq.charges(store.reader(job[0]).cif(job[1]))
def do_charge(job): tool, db, cids, seconds = job; st = store.reader(db); return list(zip(cids, props.charge(tool, [st.cif(c) for c in cids], seconds)))


class Screen:
    def __init__(self, folder, out=None, workers=None):
        self.root = Path(folder).resolve(); name = "all" if self.root == prov.ROOT else f"{self.root.name}-{hashlib.sha256(str(self.root).encode()).hexdigest()[:6]}"
        self.out = Path(out).resolve() if out else prov.ROOT / "results/screen" / name; self.st = store.Store(self.out / "store.sqlite"); self.db = str(self.st.path); self.workers = workers or cfg()["workers"]; self.key = keys(); self.limits = limit("time_limit"); self.facts, self.amd, self.files, self.registry, self.molecules, self.unavailable = {}, {}, [], [], {}, set(); self.net, self.paper, self.alias, self.reported, self.kin, self.crystal, self.hold, self.free, self.more, self.kind = {}, {}, {}, {}, {}, {}, {}, {}, {}, {}

    # ---- 1. inventory
    def inventory(self) -> dict:
        """Find and hash every source file, write the manifest, and check the molecules, before anything is computed."""
        from . import outputs
        found = discover.find(self.root); self.log = found["log"]; diff = discover.changes(self.st.files(), found["files"]); self.st.set_files(found["files"]); self.files, self.registry = self.st.files(), found["datasets"]
        found["log"]["since_last_run"] = {k: len(v) for k, v in diff.items()} | {f"{k}_first": v[:20] for k, v in diff.items()}; outputs.manifest(self, found["log"]); say(f"{len(self.files):,} CIFs in {len(self.registry)} collections; since the last run: " + ", ".join(f"{len(v):,} {k}" for k, v in diff.items()))
        self.molecules = feed.write(self.out); self.unavailable = {n for n, v in self.molecules.items() if not v["verified"]}
        if "HMF" in self.unavailable: raise SystemExit(f"HMF could not be verified, so nothing can be screened for it: {self.molecules['HMF'].get('reason') or 'its InChIKeys differ'}")
        return found["log"]

    # ---- 2. reading, cleaning, duplicates
    def read(self, rows):
        """Clean every distinct file content once. Two files with the same bytes are the same structure."""
        first = {}
        for r in rows: first.setdefault(r["sha"], r["path"])
        have = self.st.keys("clean"); self.clean({s: p for s, p in first.items() if have.get(s) not in (self.key["clean"], self.key["ions"])}); new, have, again = set(first) - set(self.facts), self.st.keys("clean"), {}
        def take(s, d):
            if a := d.get("amd"): self.amd[s] = np.array(a, np.float32)
            self.facts[s] = {k: d[k] for k in CLEAN_FACTS if k in d} | dict(cells=next((a["count"] for a in d.get("audit") or () if a["what"] == "primitive cell"), 1))          # how often the cell of the calculations fits into the file's
        for s, d in self.st.all("clean", new):
            if have[s] == self.key["clean"] and ions.doubtful(d): again[s] = first[s]          # cleaned before the second look existed, or with other rules for it
            else: take(s, d)
        self.clean(again)
        for s, d in self.st.all("clean", set(again)): take(s, d)

    def clean(self, paths):
        """Clean files, {content: path}, and store the results."""
        todo = [(s, str(self.root / p)) for s, p in paths.items()]; t0 = shown = time.time(); buf, n = [], 0
        def keep():
            self.st.put("structure", [(d["cid"], k, dict(cif=d["cif"], as_in_file=d.pop("as_in_file"))) for _, k, d in buf if "cid" in d]); self.st.put("clean", [(i, k, {a: b for a, b in d.items() if a != "cif"}) for i, k, d in buf]); buf.clear()
        if todo: say(f"clean: {len(todo):,} files to read")
        try:
            for s, d in store.spread(do_clean, todo, self.workers, self.limits["clean_s"]):
                buf.append((s, self.key["ions" if d.get("second_look") else "clean"], d)); n += 1
                if len(buf) >= 1000: keep()
                if time.time() - shown > 60: shown = time.time(); say(f"  clean: {n:,} of {len(todo):,}, {(shown - t0) / n * (len(todo) - n) / 60:.0f} min left")
        finally: keep()

    def order_of(self, r): p = cfg()["priority"]; return (p.index(r["dataset"]) if r["dataset"] in p else len(p), r["dataset"], r["path"])

    def group(self, rows):
        """Duplicates: the same composition, bond graph and number of nets, and average minimum distances that agree. Sets self.rep (structure of a file content -> its representative)."""
        tol = limit("same_structure")["value_A"]; bucket, self.rep, self.of = defaultdict(list), {}, defaultdict(list)
        for r in sorted(rows, key=self.order_of):
            s = r["sha"]; c = self.facts[s]
            if s not in self.rep:
                if "cid" not in c: self.rep[s] = "U" + s[:15]
                else:
                    b = bucket[c["formula"], c["signature"], c["nets"]]; a = self.amd.get(s); hit = next((k for k, v in b if (a is None and v is None) or (a is not None and v is not None and np.abs(a - v).max() <= tol)), None)
                    if hit is None: hit = c["cid"]; b.append((hit, a)) if not any(k == hit for k, _ in b) else None
                    self.rep[s] = hit
            self.of[self.rep[s]].append(r)
        self.sha_of = {}
        for s, i in self.rep.items():
            if self.facts[s].get("cid") == i or i[0] == "U": self.sha_of.setdefault(i, s)
        self.share_papers()

    def share_papers(self):
        """Give a structure without a paper the paper of another supplied file that shows the same crystal, see lattice.py. Computer-made structures neither give nor get one."""
        for R in self.of.values():
            for r in R: r.update(r.pop("before", {}))          # what a smaller set of files, such as the pilot's, had found
        real = lambda r: r["made"] != "hypothetical" and not (r["label"] or "").startswith("metal replaced"); known = [r for R in self.of.values() for r in R if r["doi"] and r["made"] == "made" and real(r) and self.facts[r["sha"]].get("metals")]
        lost = [i for i, R in self.of.items() if self.fact(i).get("metals") and all(real(r) and not r["doi"] for r in R)]; self.shared = {}
        if not (known and lost): return
        hit = lattice.match([(i, c, self.fact(i)) for i in lost if (c := lattice.cell(self.st.cif(i)))], [(c, self.facts[r["sha"]], r) for r in known if (c := lattice.stated(self.root / r["path"]))])
        for i, (why, q) in hit.items():
            self.shared[i] = q["path"]
            for r in self.of[i]: r.update(before={k: r[k] for k in ("doi", "made", "evidence")}, doi=q["doi"], made="made", evidence=f"The crystal structure was reported in {q['doi']}: {self.place(q)}, a file of that paper, has the same lattice number for number and {why}.")

    def fact(self, i) -> dict: return self.facts[self.sha_of[i]]
    def label(self, i): L = [r["label"] or "" for r in self.of[i]]; return "neutral" if any(x.startswith("neutral") for x in L) and not any(x.startswith("charged") for x in L) else "charged" if any(x.startswith("charged") for x in L) else None

    # ---- 3. checks
    def crystals(self) -> dict:
        """{crystal: [(metal atoms per volume, structure, source file)]}: all supplied files of one structure determination."""
        out = defaultdict(list)
        for i in self.of:
            c = self.fact(i)
            if c.get("metals") and c.get("volume"):
                for r in self.of[i]:
                    if k := evidence.crystal(r["ref"]): out[k].append((sum(c["metals"].values()) / c["volume"], i, r))
        return out

    def skeletons(self):
        """Where a file draws something that cannot be: is the framework itself sound?"""
        ids = [i for i in self.of if self.fact(i).get("defects")]; self.compute("skeleton", ids, do_skeleton, self.limits["clean_s"]); have = self.st.keys("skeleton")
        for i, r in self.st.all("skeleton", set(ids)):
            if have[i] == self.key["skeleton"] and "defects" in r: self.facts[self.sha_of[i]] = self.fact(i) | dict(skeleton=r)

    def balances(self):
        """Count the charges once more with the corrected rules. The result takes the place of the balance from the cleaning, for the cell of the file like all other facts.
        Where the charge stays unknown but the bonds are those of MOF-5's zinc cluster, its oxygen atoms are counted, because the class rule for that cluster asks for them."""
        ids = [i for i in self.of if balance.ask(self.fact(i))]; self.compute("balance", ids, do_balance, self.limits["clean_s"]); have = self.st.keys("balance")
        for i, r in self.st.all("balance", set(ids)):
            if have[i] == self.key["balance"] and "verdict" in r: c = self.fact(i); self.facts[self.sha_of[i]] = c | dict(charge=per_cell(r, c["cells"]))
        ids = [i for i in self.of if like_zinc_oxide(self.fact(i))]; self.compute("bare_oxygens", ids, do_bare_oxygens, self.limits["clean_s"]); have = self.st.keys("bare_oxygens")
        for i, r in self.st.all("bare_oxygens", set(ids)):
            if have[i] == self.key["bare_oxygens"] and "bare_oxygens" in r: c = self.fact(i); self.facts[self.sha_of[i]] = c | dict(charge=c["charge"] | per_cell(r, c["cells"]))

    def ends(self):
        """Name solvent and gas molecules on metals that the cleaning did not know. The charge is balanced again with them, and the framework is identified without them."""
        ids = [i for i in self.of if (q := self.fact(i).get("charge")) and q["verdict"] == "undetermined" and "unusual_state" not in q and self.fact(i).get("metals")]; self.compute("ends", ids, do_ends, self.limits["clean_s"]); have = self.st.keys("ends")
        for i, r in self.st.all("ends", set(ids)):
            if have[i] != self.key["ends"] or "charge" not in r: continue
            c = self.fact(i); n = c["cells"]; q = per_cell(r["charge"], n); self.facts[self.sha_of[i]] = c = c | dict(charge=c["charge"] | q if q["verdict"] == "undetermined" else q, coordinated=c["coordinated"] | {k: v * n for k, v in r["on_metals"].items()})
            if "net" in r: self.free[i] = r["net"]; c |= dict(core=r["net"]["core"], nets=r["net"]["nets"])

    def lacking(self):
        """Where a formula needs hydrogens that the file does not show, or a metal charge outside the usual ones: could they be there, or are loose ions missing?"""
        ids = [i for i in self.of if loose.wanted(self.fact(i))]; self.compute("loose", ids, do_loose, self.limits["clean_s"]); have = self.st.keys("loose")
        for i, r in self.st.all("loose", set(ids)):
            if have[i] == self.key["loose"] and "high" in r: c = self.fact(i); self.facts[self.sha_of[i]] = c | dict(charge=c["charge"] | dict(lacks=loose.lacks(c["charge"], r, c["cells"]), room_for_hydrogens=sum(r["room"].values()) * c["cells"]))

    def incomplete(self) -> dict:
        """{structure: (what is missing, why it is thought so)} for structures whose every file lacks something that fills the pores: ions that balance the framework, or metal-bearing
        parts that another sound file of the same crystal, or the entry of the Crystallography Open Database for it, still holds."""
        narrow = "so this file cannot show that HMF fits"; out = {i: ("ions missing", f"{w}. Ions in the pores make them narrower, {narrow}") for i, w in self.without_ions().items()}; self.crystal = self.crystals(); share = limit("same_content")["share"]; sound, top = {}, {}
        for k, L in self.crystal.items():
            if len({i for _, i, _ in L}) > 1:
                for m, i, r in L:
                    if i not in sound: sound[i] = judge.status(judge.early(self.fact(i), self.label(i)))[1] not in ("A", "B")
                    if sound[i] and (k not in top or (-m, self.order_of(r)) < (-top[k][0], self.order_of(top[k][1]))): top[k] = (m, r)
        for i in self.of:
            c = self.fact(i)
            if i in out or not (c.get("metals") and c.get("volume")): continue
            n = sum(c["metals"].values()); why = []
            for r in self.of[i]:
                k = evidence.crystal(r["ref"]); e = evidence.compared().get(k)
                if k in top and n / c["volume"] < share * top[k][0]: why.append(f"it holds {n} metal atoms where {self.place(top[k][1])}, another file of the same crystal, holds {top[k][0] * c['volume']:.0f}")
                elif e and e["share"] < share: why.append(f"it holds {e['metals_in_file']} of the {e['metals_in_entry']} metal atoms that the published crystal has in this cell (Crystallography Open Database {e['entry']}{', ' + e['doi'] if e['doi'] else ''})")
                else: break
            else: out[i] = ("part missing", f"a part of the crystal is missing from the file: {why[0]}. What is missing fills part of the space, {narrow}")
        same = lambda c: (c["n"], sum(c["metals"].values()), {e for e in c["elements"] if e not in c["metals"]}); model = lambda r: (r["label"] or "").startswith("metal replaced")
        for i in self.of:          # a computer model with another metal lacks what the crystal lacks that it was made from
            if i in out or not all(map(model, self.of[i])) or not self.fact(i).get("metals"): continue
            for r in self.of[i]:
                if hit := next(((out[j], q) for _, j, q in self.crystal.get(evidence.crystal(r["ref"]), ()) if j in out and not model(q) and same(self.fact(j)) == same(self.fact(i))), None):
                    out[i] = (hit[0][0], f"it is a computer model made from {self.place(hit[1])} by replacing a metal, and that file is incomplete: {hit[0][1]}"); break
        return out

    def place(self, r): return "/".join(x for x in (r["dataset"], r["part"], r["name"]) if x)

    def second(self, i) -> str | None:
        """What confirms that a file holds the whole crystal: a file of the same framework, or one of the same crystal with as many metal atoms, from a collection made by other people, or the entry of the Crystallography Open Database."""
        kin = {d: k for k, g in enumerate(cfg()["same_makers"]) for d in g}; who = lambda r: kin.get(r["dataset"], r["dataset"]); mine = {who(r) for r in self.of[i]}; c = self.fact(i); m = sum(c["metals"].values()) / c["volume"]; share = limit("same_content")["share"]
        for r in sorted((r for j in {i, *self.kin.get(self.core(i), ())} for r in self.of[j]), key=self.order_of):
            if who(r) not in mine or len(mine) > 1 and who(r) != who(self.of[i][0]): return self.place(r)
        for r in self.of[i]:
            k = evidence.crystal(r["ref"])
            if hit := next((x for d, _, x in sorted(self.crystal.get(k, ()), key=lambda t: self.order_of(t[2])) if who(x) not in mine and share <= d / m <= 1 / share), None): return self.place(hit)
            if (e := evidence.compared().get(k)) and e["share"] >= share: return f"Crystallography Open Database {e['entry']}"
        return None

    def without_ions(self) -> dict:
        """{structure: why} for files that lack ions which balance their framework. Six signs, the surest first:
        - the formula lacks more positive charge than hydrogens could make up for;
        - the collection says that the file carries a net charge, or another file of the same crystal and framework holds ions that this one does not. Neither counts if a collection calls the file neutral;
        - the abstract of its own paper names the ions (config/screen.yaml#ions_in_papers);
        - a collection that keeps the ions calls the framework of this crystal charged, from the CSD's own chemical diagram, but there are none in the file, and it calls the same framework uncharged in no other crystal;
        - that collection does not hold this crystal, but calls the same framework charged in others and uncharged in none, and the formula of the file is not neutral with one usual charge for each metal;
        - more crystals of this framework are called charged or hold ions than are called neutral, and its own formula is not neutral with one usual charge for each metal. A crystal of which both is said does not count.
        That hydrogens may be missing from a file is no reason to doubt that it is called charged: where a file of the same crystal carries the Cambridge collection's own word, that says charged just as often (docs/SCREEN.md)."""
        keeps = lambda i: bool({"counterions", "metal_complex_kept"} & set(self.fact(i).get("flags", ()))); full, out = defaultdict(dict), {}; graph = lambda i: evidence.loose(self.fact(i)) or i; key = lambda i, r: (evidence.crystal(r["ref"]), graph(i))
        for i in self.of:
            c = self.fact(i)
            if keeps(i) and evidence.loose(c):
                for r in self.of[i]: full[key(i, r)][i] = r
            if "charge" in c and c["charge"].get("lacks") == "loose cations":
                n = c["charge"]["room_for_hydrogens"]; out[i] = f"its formula lacks {c['charge']['protons_missing_at_least']} positive charges, and its oxygens and nitrogens have room for {f'only {n}' if n else 'none'} of the hydrogens that could make up for them, so loose cations are missing from the file"
        for i in self.of:
            c, label = self.fact(i), self.label(i)
            if i in out or "charge" not in c or label == "neutral" or (label is None and keeps(i)): continue
            other = min((r for x in self.of[i] for j, r in full.get(key(i, x), {}).items() if j != i), key=self.order_of, default=None)
            if label == "charged": out[i] = "its collection says that this file carries a net charge, " + (f"and {self.place(other)} holds the ions that balance it" if other else "so ions that balance the framework are missing from it")
            elif label is None and other: out[i] = f"{self.place(other)}, another file of the same crystal, holds ions that this one lacks"
        told = {(e["doi"], x): e["ions"] for e in cfg()["ions_in_papers"] for x in e["formula"]}; named = {key(i, r): (r["doi"], x) for i in self.of for r in self.of[i] if (x := told.get((r["doi"], self.fact(i).get("formula"))))}
        says, whole, votes = defaultdict(dict), defaultdict(dict), defaultdict(lambda: defaultdict(dict))          # {(crystal, bond graph): {is the framework called charged: file}} and {bond graph: the same} for the collection that keeps ions; {bond graph: {crystal: {is it charged: file}}} for all
        for i in self.of:
            for r in sorted(self.of[i], key=self.order_of):
                l = r["label"] or ""
                if l.startswith("framework "): says[key(i, r)].setdefault(l.startswith("framework charged"), (i, r)); whole[graph(i)].setdefault(l.startswith("framework charged"), r)
                if keeps(i) or l.startswith(("charged", "framework charged", "neutral", "framework uncharged")): votes[graph(i)][evidence.crystal(r["ref"])].setdefault(keeps(i) or l.startswith(("charged", "framework charged")), r)
        for i in self.of:
            c = self.fact(i)
            if "charge" not in c or i in out or keeps(i) or "unclear_molecule_kept" in c["flags"]: continue
            files = sorted(self.of[i], key=self.order_of); two = ". Another collection calls it neutral, so the two disagree" if self.label(i) == "neutral" else ""
            if x := next((named[key(i, r)] for r in files if key(i, r) in named), None): out[i] = f"its own paper ({x[0]}) gives {x[1]} that balance the framework, but this file holds no ion"; continue
            said = [x for r in files if (x := says.get(key(i, r)))]
            if said and all(True in x for x in said):          # a framework that another crystal shows uncharged can do without ions
                j, r = min((x[True] for x in said), key=lambda x: x[0] != i); out[i] = self.place(r) + (" is" if j == i else ", another file of the same crystal, is") + " named as a charged framework by a collection that keeps the ions, but " + ("no ion was found in it" if j == i else "this file holds no ion") + two; continue
            if not said and set(w := whole.get(graph(i), {})) == {True} and not loose.plain(c): out[i] = f"{self.place(w[True])}, another crystal of the same framework, is named as a charged framework by a collection that keeps the ions and calls none of its crystals uncharged, but this file holds no ion{two}"; continue
            v = [x for x in votes.get(graph(i), {}).values() if len(x) == 1]; yes = sorted((x[True] for x in v if True in x), key=self.order_of)
            if 2 * len(yes) > len(v) and not loose.plain(c): out[i] = f"{len(yes)} of the {len(v)} crystals of this framework whose charge the collections tell are called charged or hold ions, for example {self.place(yes[0])}, but this file holds no ion{two}"
        return out

    def core(self, i):
        """What identifies the framework of a structure: the surroundings of its atoms, the number of nets, and how they close. None where that was not worked out."""
        k = self.version(i); return self.alias.get(k, k)

    def version(self, i):
        """The same for this one structure, before versions of one crystal are taken together."""
        if not (r := self.net.get(i)): return None
        return (r["core"], evidence.count(self.fact(i), r["nets"]), r["net"]) if r.get("core") else evidence.unnamed(next((q["ref"] for q in sorted(self.of[i], key=self.order_of) if q["ref"]), None), self.fact(i))

    def is_a(self, i, name) -> bool:
        """Is it this named framework? A structure that failed before its net was worked out is compared by the surroundings of its atoms alone."""
        r = self.refs.get(name); return bool(r) and (self.core(i) == r["core"] if i in self.net else evidence.loose(self.fact(i)) == r["loose"])

    def evidence(self):
        self.refs = evidence.references(self.st); self.names = evidence.names(self.refs); self.flex = evidence.flexible(self.refs); self.tested = order.measured()

    def compute(self, stage, ids, work, seconds, extra=()): return store.compute(self.st, stage, [(i, (self.db, i, *extra)) for i in ids], work, self.key[stage], self.workers, seconds)

    def check(self):
        """Checks A to G for every distinct structure, each only for those that got that far."""
        ids = [i for i in self.of]; self.skeletons(); self.balances(); self.ends(); self.lacking(); self.lost = self.incomplete(); self.early = {i: judge.early(self.fact(i), self.label(i), self.lost.get(i)) for i in ids}; go = [i for i in ids if judge.status(self.early[i])[0] not in (judge.FAIL, judge.OPEN)]
        self.compute("opening", go, do_opening, self.limits["zeo_s"]); ok = self.key["opening"]; have = self.st.keys("opening"); self.opening = {i: r for i, r in self.st.all("opening", set(go)) if have[i] == ok}
        opens = {i for i in self.of for r in self.of[i] if evidence.opens(r, self.fact(i))}; own = opens | {i for i in self.of for r in self.of[i] if evidence.own(r["doi"], self.fact(i))}; bends = evidence.elements_of_flexible(self.refs); wide = {i for i in go if self.opening[i].get("verdict") in ("pass", "review")}; kin = {evidence.loose(self.fact(i)) for i in wide | opens} - {None}
        named = [i for i in go if i in wide or i in own or evidence.loose(self.fact(i)) in kin or any(e <= set(self.fact(i)["elements"]) for e in bends)]          # the only structures for which it matters which framework they are
        self.compute("net", [i for i in named if i not in self.free], do_net, self.limits["property_s"]); have = self.st.keys("net"); self.net = {i: r for i, r in self.st.all("net", set(named) - set(self.free)) if have[i] == self.key["net"]} | {i: self.free[i] for i in named if i in self.free}; self.merge(); self.paper = evidence.by_paper([(i, r["doi"], self.fact(i)) for i in self.of for r in self.of[i] if r["doi"]], self.core)
        self.opens = evidence.opening_frameworks([(i, r, self.fact(i)) for i in self.of for r in self.of[i]], self.core)
        fits = [i for i in go if (z := self.opening[i]).get("verdict") in ("pass", "review") or ("verdict" in z and (self.core(i) in self.flex or self.core(i) in self.opens))]
        self.compute("fit", fits, do_fit, self.limits["property_s"]); have = self.st.keys("fit"); self.fits = {i: r for i, r in self.st.all("fit", set(fits)) if have[i] == self.key["fit"]}
        near = [i for i in fits if evidence.grip_matters(self.fact(i))]; self.compute("grip", near, do_grip, self.limits["property_s"]); have = self.st.keys("grip")          # do the metals of the weakest bonds hold the framework at all?
        for i, r in self.st.all("grip", set(near)):
            if have[i] == self.key["grip"] and r.get("linkages"): self.fact(i)["framework_linkages"] = r["linkages"]
        ring = [i for i in fits if evidence.rings_matter(self.fact(i))]; self.compute("rings", ring, do_rings, self.limits["property_s"]); have = self.st.keys("rings")          # is it an azolate that holds the metals, or a neutral ring?
        for i, r in self.st.all("rings", set(ring)):
            if have[i] == self.key["rings"]: self.fact(i)["rings"] = r.get("rings", {})
        files = defaultdict(list)
        for i in fits: files[self.core(i) or i].append((evidence.metal_class(self.fact(i)), i not in self.lost and evidence.trusted(self.fact(i))))
        self.kind = {k: evidence.common_class(v) for k, v in files.items()}
        flat = [i for i in fits if self.fact(i)["rank"] < 3 and judge.status(judge.pore(self.opening[i], self.fits.get(i), self.flex.get(self.core(i)), self.opens.get(self.core(i))))[0] not in (judge.FAIL, judge.OPEN)]
        self.compute("hold", flat, do_hold, self.limits["property_s"]); have = self.st.keys("hold"); self.hold = {i: r for i, r in self.st.all("hold", set(flat)) if have[i] == self.key["hold"]}; self.verdicts = {i: self.verdict(i) for i in ids}; self.bare()

    def bare(self):
        """Which metals of the passing structures have a place for one more ligand, for the warnings. The rule of the cleaning misses many of them."""
        ids = [i for i, v in self.verdicts.items() if v["status"] == judge.PASS]; self.compute("bare", ids, do_bare, self.limits["property_s"]); have = self.st.keys("bare")
        for i, r in self.st.all("bare", set(ids)):
            if have[i] == self.key["bare"] and "of" in r: times = sum(self.fact(i)["metals"].values()) / r["of"]; self.facts[self.sha_of[i]] = self.fact(i) | dict(open_metals={e: round(n * times) for e, n in r["metals"].items()})          # per cell of the file

    def merge(self):
        """Let every version of one crystal count as one framework, and note for each framework which file proves that it was made."""
        files = [(i, r, self.fact(i)) for i in self.net for r in self.of[i]]; self.alias = {}; self.alias, self.more = evidence.versions(files, self.core); self.reported = {}
        self.same, sets = evidence.twins([(i, r["ref"], f) for i, r, f in files if not (r["label"] or "").startswith("metal replaced")], self.core, lambda i: lattice.cell(self.st.cif(i))); self.same |= {x["crystal"]: x["same_as"] for x in cfg().get("same_framework") or ()}; two = evidence.one_crystal([(i, r["ref"], f) for i, r, f in files], self.core, self.same, sets)
        self.alias = {c: two.get(k, k) for c in {*self.alias, *two} for k in [self.alias.get(c, c)]}
        for x in self.refs.values(): x["core"] = self.alias.get(x["core"], x["core"])
        self.names = evidence.names(self.refs); self.flex = evidence.flexible(self.refs); self.kin = defaultdict(list)          # framework -> its structures, whatever their verdict
        for i in self.net:
            if k := self.core(i): self.kin[k].append(i)
            for r in self.of[i]:
                if r["made"] == "made" and (k := self.core(i)) and (k not in self.reported or self.order_of(r) < self.order_of(self.reported[k])): self.reported[k] = r

    def compound(self, ref) -> str: n = evidence.family(ref); return self.same.get(n, n)          # one name for a compound, whether a file is named by a refcode or by an article

    def doi(self, i): return next((r["doi"] for r in self.of[i] if r["doi"]), None)

    def stability(self, i) -> dict:
        c = self.fact(i); k = self.core(i)
        if "rings" not in c and evidence.rings_matter(c): c.update(do_rings((self.db, i)))          # a structure that did not get as far as check G
        return {a: evidence.stable(c, a, self.names.get(k, []), self.paper.get(k), self.doi(i), self.kind.get(k or i)) for a in judge.CASE}

    def verdict(self, i) -> dict:
        c = self.fact(i); late = i in self.opening; return judge.verdict(c, self.opening.get(i), self.fits.get(i), self.stability(i) if i in self.fits else None, self.flex.get(self.core(i)) if late else None, self.label(i), self.opens.get(self.core(i)) if late else None, self.lost.get(i), self.hold.get(i))

    # ---- 4. properties and order of the frameworks that pass
    def made(self, i) -> tuple:
        """(made, hypothetical or unknown, evidence, DOI) from whichever source file says most."""
        R = self.of[i]; r = next((r for w in ("made", "hypothetical") for r in R if r["made"] == w), R[0])
        if r["made"] != "made" and (m := next((m for n in self.names.get(self.core(i), []) if (m := self.tested.get(n)) and m["doi"] and m["not_ranked_because"] != order.MODIFIED), None)): return "made", f"The framework was made and its HMF uptake measured in {m['doi']}. The file itself: {r['evidence']}", r["doi"]
        if r["made"] != "made" and (o := self.reported.get(self.core(i))): return "made", f"Another crystal of this framework, {o['name']}: {o['evidence']} The file itself: {r['evidence']}", r["doi"]
        return r["made"], r["evidence"], r["doi"]

    def best(self) -> dict:
        """One structure for each framework that passes: passing at both pH first, then the fewest doubts about its file, then the most water on its metals, because they carry it in use."""
        g = defaultdict(list)
        for i, v in self.verdicts.items():
            if v["status"] == judge.PASS: g[self.core(i) or i].append(i)
        self.wettest = {}          # {compound: (ligands per metal atom, file, structure)}, from the file with the most water and solvent on its metals
        for i in self.of:
            for r in self.of[i]:
                if r["ref"] and (n := self.held(i)): k = self.compound(r["ref"]); self.wettest[k] = max(self.wettest.get(k, (0, "", "")), (n, r["path"], i))
        def doubt(i):
            c = self.fact(i); n = len(c["flags"]) + (c["charge"]["verdict"] != "balanced" or warn.states(c) is not None) + (self.second(i) is None) + bool(warn.stripped(c, self.part(i), self.sibling(i)) or self.fuller(i))
            return self.verdicts[i]["differs"] is not None, n + 2 * bool(set(c["coordinated"]) - warn.AQUA), -self.held(i, ("water",)), self.made(i)[0] != "made", self.order_of(self.of[i][0])          # solvent on the metals counts twice: water takes its place, so such a file shows neither the pores nor the walls in use
        return {k: sorted(v, key=doubt) for k, v in g.items()}

    def wet(self, i) -> tuple | None:
        """(opening, file) of the widest file of the same framework that has water on its metals, if none of those lets HMF in and this file has no such water. In use the metals carry water."""
        if set(self.fact(i)["coordinated"]) & warn.AQUA: return None
        out = []
        for j in self.kin.get(self.core(i), ()):
            if (h := set(self.fact(j)["coordinated"])) and h <= warn.AQUA and "limiting_A" in (z := self.opening.get(j) or {}):
                if z["limiting_A"] >= pores.width() and (self.fits.get(j) or {}).get("fits"): return None
                out.append((z["limiting_A"], self.place(self.of[j][0])))
        return max(out) if out else None

    def shut(self, i) -> tuple | None:
        """(opening, file, ligands) of the widest file of the same framework that holds something on its metals, if none of those lets HMF in, this file holds nothing there, and wet() does not say it already."""
        if self.fact(i)["coordinated"] or self.wet(i): return None
        out = []
        for j in self.kin.get(self.core(i), ()):
            if (h := set(self.fact(j)["coordinated"])) and "limiting_A" in (z := self.opening.get(j) or {}):
                if z["limiting_A"] >= pores.width() and (self.fits.get(j) or {}).get("fits"): return None
                out.append((z["limiting_A"], self.place(self.of[j][0]), sorted(h - warn.AQUA)))
        return max(out) if out and max(out)[2] else None

    def part(self, i): return "; ".join(sorted({(r["label"] or "") + ("; all solvent removed, by its file name" if evidence.strips(r) and "solvent removed" not in (r["label"] or "") else "") for r in self.of[i]}))

    def held(self, i, what=None) -> float:
        """Water and solvent molecules on the metals, per metal atom. what: only these."""
        c = self.fact(i); return round(sum(n for k, n in (c.get("coordinated") or {}).items() if what is None or k in what) / max(1, sum((c.get("metals") or {}).values())), 3)

    def sibling(self, i) -> tuple | None:
        """(file, True, its verdict unless it passes) of a file of the same compound with more water or solvent on its metals, or (file, False, None) of one that holds more of the crystal in another way."""
        n = self.held(i); x = next((x for r in self.of[i] if r["ref"] and (x := self.wettest.get(self.compound(r["ref"]))) and x[0] > n), None)
        if x: v = self.verdicts[x[2]]; return x[1], True, None if v["status"] == judge.PASS else f"{v['status']} at check {v['check']}"
        return (x, False, None) if (x := self.fuller(i)) else None

    def fuller(self, i) -> str | None:
        """Another file of the same crystal that holds more of the framework, such as a ligand that was taken off the metal in this one."""
        c = self.version(i); hit = [self.more.get((evidence.crystal(q["ref"]), c)) for q in self.of[i]]; return hit[0]["path"] if hit and all(hit) else None

    def charges(self, ids, atoms=4000, most=24):
        """PACMAN's charges, the largest structures first. Starting the program takes longer than a small structure does, so small ones go in batches."""
        tool = "pacman"
        have = self.st.keys(tool); todo = sorted((i for i in ids if have.get(i) != self.key[tool]), key=lambda i: -self.fact(i)["n_calc"]); jobs = []
        if not todo: return
        for i in todo:
            if not jobs or len(jobs[-1]) >= most or sum(self.fact(j)["n_calc"] for j in jobs[-1]) + self.fact(i)["n_calc"] > atoms: jobs.append([])
            jobs[-1].append(i)
        say(f"{tool}: {len(todo)} to do"); t0 = shown = time.time(); n = 0
        with ProcessPoolExecutor(self.workers) as ex:
            for f in as_completed([ex.submit(do_charge, (tool, self.db, j, self.limits["property_s"])) for j in jobs]):
                self.st.put(tool, [(i, self.key[tool], r) for i, r in f.result()]); n += len(f.result())
                if time.time() - shown > 60: shown = time.time(); say(f"  {tool}: {n} of {len(todo)}, {(shown - t0) / n * (len(todo) - n) / 60:.0f} min left")
        say(f"  {tool}: done in {(time.time() - t0) / 60:.1f} min")

    def properties(self, ids, more=True):
        """First what the order rests on, then what only describes a framework, unless more is off."""
        s = self.limits["property_s"]; self.compute("contacts", ids, do_contacts, s); self.compute("room", ids, do_room, s)
        for tool, stage in (("pacman", "water"), ("eqeq", "water_eqeq")):
            if "water" in self.unavailable: continue
            self.charges(ids) if tool == "pacman" else self.compute("eqeq", ids, do_eqeq, s); self.compute(stage, ids, do_water, s, (tool,)); self.compute(f"{stage}_sites", [i for i, r in self.st.all(stage, set(ids)) if r.get("converged") is False], do_settle, s, (tool,))
        if not more: return
        if "levulinic_acid" not in self.unavailable: self.compute("acid", ids, do_acid, s)
        self.compute("geometry", ids, do_geometry, s); self.compute("without_metal", ids, do_without_metal, s); self.compute("on_metals", ids, do_on_metals, s); self.compute("heavy_size", ids, do_heavy_size, s); vars(self).pop("heavy_size", None)

    def rows(self, best) -> list:
        """One row per passing framework with the values it is ordered by."""
        want = {v[0] for v in best.values()}; P = {s: dict(self.st.all(s, want)) for s in ("geometry", "contacts", "room", "acid", "water", "water_eqeq", "without_metal", "on_metals")}; seen = order.measured(); R = []
        for s in ("water", "water_eqeq"):          # where uniform insertion did not settle, the value from placements around the strong sites
            P[s] = {i: r | dict(found_by="uniform insertion") for i, r in P[s].items()} | {i: P[s][i] | r | dict(found_by="insertion around the strong sites") for i, r in self.st.all(f"{s}_sites", want) if P[s].get(i, {}).get("converged") is False}
        for k, v in best.items():
            i = v[0]; p = {s: P[s].get(i, {"not_assessed": "not computed"}) for s in P}; c, w, e = p["contacts"], p["water"], p["water_eqeq"]; ok = "strict" in c; name = self.names.get(k, []); m = next((seen[n] for n in name if n in seen), None)
            R.append(dict(id=i, core=k, names=name, others=v[1:], props=p, measured=m, room=p["room"].get("packed_mg_g"), pi=c["strict"]["faces_mmol_g"] if ok else None, hbond=c["strict"]["donors_mmol_g"] + c["strict"]["acceptors_mmol_g"] if ok else None,
                          dry=w.get("dry") if w.get("converged") else None, dry_eqeq=e.get("dry") if e.get("converged") else None))
        return R

    def rank(self) -> dict:
        """The order over all passing frameworks, and separately for those passing at each pH."""
        self.chosen = self.best(); self.properties([v[0] for v in self.chosen.values()]); R = self.rows(self.chosen); full = [r for r in R if None not in (r["room"], r["pi"], r["hbond"])]; self.unranked = [r for r in R if r not in full] if len(full) < len(R) else []
        self.ranking = order.put(full); order.weights(self.ranking); order.other_charges(self.ranking); by = {r["id"]: r for r in self.ranking}
        for a in judge.CASE:
            for r in order.put([dict(r) for r in full if self.verdicts[r["id"]]["cases"][a]["status"] == judge.PASS]): by[r["id"]][f"rank_{a}"], by[r["id"]][f"tier_{a}"] = r["rank"], r["tier"]
        self.dried = self.without_water(full); return self.ranking

    def without_water(self, full) -> list:
        """What a missing water does to the order. Some frameworks stand in it with the water on their metals and also pass as a file that lost it. One entry for each: both rows, the second with
        the rank it would have if the dried files stood for all of them. Where only a dried file exists, nothing shows the difference, so this is the measure for it."""
        at = lambda i: [c["status"] for c in self.verdicts[i]["cases"].values()]; pair = {}
        for r in full:
            if self.held(r["id"], warn.AQUA) and (j := next((j for j in r["others"] if not self.held(j) and at(j) == at(r["id"]) and (self.sibling(j) or (0, 0))[1]), None)): pair[r["core"]] = [j]
        if not pair: return []
        self.properties([v[0] for v in pair.values()], more=False); dry = {r["core"]: r for r in self.rows(pair) if None not in (r["room"], r["pi"], r["hbond"])}; wet = {r["core"]: r for r in self.ranking}
        return [(wet[r["core"]], r) for r in order.put([dict(dry.get(r["core"], r)) for r in full]) if r["core"] in dry]

    def abstracts(self):
        """Fetch the abstracts of the papers behind the frameworks that pass, so that the tables can say what they mention about water and acid. No verdict uses them."""
        papers.fetch({r["doi"] for i, v in self.verdicts.items() if v["status"] == judge.PASS for r in self.of[i] if r["doi"]}, limit("time_limit")["abstracts_s"])

    def run(self, rows, where):
        """All checks, properties and outputs for a set of source files."""
        from . import outputs
        self.facts, self.free = {}, {}          # an earlier run in this process, such as the pilot, has added to what the store says about its files
        self.read(rows); self.group(rows)
        if where == "full" and self.shared: say(f"papers: {len(self.shared):,} structures belong to the paper of another file that shows the same crystal"); outputs.manifest(self, self.log | dict(papers_from_the_same_crystal=len(self.shared)))
        self.evidence(); self.check(); self.abstracts(); self.rank(); return outputs.write(self, rows, self.out if where == "full" else self.out / where, where)


def choose(files, n, seed) -> list:
    """Source files for the pilot, in the order they are tried: one from every collection, then one from every part of every collection, then round again. Random within a part."""
    rng = random.Random(seed); part = defaultdict(list)
    for r in files: part[r["dataset"], r["part"]].append(r)
    for k in sorted(part): part[k].sort(key=lambda r: r["path"]); rng.shuffle(part[k])
    by = defaultdict(list)
    for k in sorted(part, key=lambda k: -len(part[k])): by[k[0]].append(k)
    first = [by[d][0] for d in sorted(by)]; rest = [k for d in sorted(by) for k in by[d][1:]]; again = sorted(part, key=lambda k: (-len(part[k]), k)); out, turn = [], 0
    while len(out) < 40 * n and any(turn < len(v) for v in part.values()): out += [part[k][turn] for k in (first + rest if turn == 0 else again) if turn < len(part[k])]; turn += 1
    return out


def main(args):
    p = argparse.ArgumentParser(prog="bin/run.py screen", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("folder"); p.add_argument("--pilot-only", action="store_true"); p.add_argument("--full", action="store_true"); p.add_argument("--out"); p.add_argument("--workers", type=int); p.add_argument("--heavy-hours", type=float); p.add_argument("--export", nargs="+", metavar="ID"); a = p.parse_args(args)
    if not Path(a.folder).is_dir(): raise SystemExit(f"{a.folder} is not a folder")
    from . import gate
    if a.export:
        from . import outputs
        s = Screen(a.folder, a.out, a.workers); s.files = s.st.files(); L = {r["mof_id"] for r in csv.DictReader(open(s.out / "structures.csv", encoding="utf-8")) if r["mof_id"] in a.export}; have = s.st.keys("clean"); rows = [r for r in s.files if r["sha"] in have]; s.read(rows); s.group(rows); s.evidence(); s.check(); s.stage_keys = {}
        for i in a.export: outputs.export(s, i, s.out / "structures") if i in L else say(f"{i} is not in this run")
        return say(f"written to {s.out / 'structures'}")
    with prov.exclusive("screen"):
        s = Screen(a.folder, a.out, a.workers); s.inventory()
        if not s.files: raise SystemExit("no CIF found")
        ok = gate.pilot(s)
        if not ok: raise SystemExit("the pilot's quality gate did not pass; see " + str(s.out / "pilot/quality_gate.md"))
        if a.pilot_only: say("pilot finished; its gate passed"); return
        s.run(s.files, "full"); heavy.run(s, a.heavy_hours if a.heavy_hours is not None else cfg()["heavy"]["hours"], s.out, cfg()["heavy"]["binding_only_hours"])
        from . import outputs, report
        gate.final(s); c = outputs.write(s, s.files, s.out, "full"); end = report.closing(s, c); outputs.text(s.out / "closing.md", end); say(end)
