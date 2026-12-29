"""Which CIFs are there, and where do they come from? Source files are only read.

Every directory below the given folder is searched except the ones config/screen.yaml excludes; what those hold is counted
in the log. A collection is recognised by the files it comes with. A folder nothing is known about is still screened, under
its own name, with its provenance marked unresolved.
"""
from __future__ import annotations
import csv, fnmatch, functools, hashlib, os, re, time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from .settings import cfg

CIF = (".cif", ".cif.gz")
PAPERS = re.compile(r"readme|licen|manifest|metadata|\.(csv|tsv|xlsx)$", re.I)          # what a collection usually comes with
REFCODE = re.compile(r"([A-Za-z]{6}(?:\d{2})?)(?=[_.]|$)")
RSC = re.compile(r"([a-z]\d[a-z]{2}\d{5}[a-z0-9])\d*(?=[_-])"); ACS = re.compile(r"([a-z]{2})(\d[a-z]\d{5})(?=[_-])")
OLD = re.compile(r"((?:ja|ic|cg|cm|jp|la|ol|om|ie|jo|nl|am|ac|es|ci|ct|mp|jz|cs|sc|nn|cr)\d{5,7}[a-z]{0,2}\+?)(?=[_.-]|si\d|$)")          # ACS articles up to 2015 have this code as the end of their DOI
OF = "Papers report these structures: "


def walk(root) -> tuple:
    """{directory: (CIF names, other names)} and what was left out, as {directory: number of CIFs in it}."""
    skip, start = set(cfg()["skip_directories"]), tuple(cfg()["skip_prefixes"]); out, left = {}, {}
    for d, sub, names in os.walk(root):
        for s in [s for s in sub if s in skip or s.startswith(start)]:
            sub.remove(s); n = sum(f.endswith(CIF) for _, _, fs in os.walk(Path(d, s)) for f in fs)
            if n: left[str(Path(d, s).relative_to(root))] = n
        sub.sort(); c = sorted(f for f in names if f.lower().endswith(CIF) and not f.startswith(".")); out[Path(d)] = (c, sorted(f for f in names if f not in c and not f.startswith(".")))
    return out, left


def recognise(d, cifs, other, tree) -> dict | None:
    for r in cfg()["datasets"]:
        if "layout" in r:
            if all(d / x in tree for x in r["layout"]): return r
        elif hit := [f for f in (*other, *cifs[:50]) if fnmatch.fnmatch(f, r["marker"])]:
            if "says" not in r: return r
            text = (d / hit[0]).read_text(errors="replace")[:20000]
            if r["says"].lower() in " ".join(text.split()).lower(): return dict(r, version=m[1] if (m := re.search(r.get("version_from", "$^"), " ".join(text.split()))) else r.get("version", "not stated"))
    return None


def boundaries(root, tree) -> dict:
    """{directory: rule or None}: where one collection ends and the next begins."""
    below = Counter()
    for d, (c, _) in tree.items():
        for p in (d, *d.parents):
            below[p] += len(c)
            if p == root: break
    out = {}
    for d, (c, other) in tree.items():                      # top-down, as os.walk gives them
        if not below[d] or any(p in out for p in d.parents): continue
        r = recognise(d, c, other, tree)
        if r or c or (d != root and any(PAPERS.search(f) for f in other)): out[d] = r
    return out


def tables(d) -> dict:
    """File stem -> (reference code, DOI, common name) from CoRE-style tables next to a collection's files."""
    out = {}
    for p in sorted(d.glob("*.csv")):
        with open(p, encoding="utf-8-sig", errors="replace", newline="") as f:
            rows = csv.DictReader(f)
            if not {"coreid", "refcode", "DOI"} <= set(rows.fieldnames or ()): continue
            for r in rows: d = r["DOI"].strip().lower(); out[r["coreid"]] = out[r["refcode"]] = (r["refcode"], d if d.startswith("10.") else None, None if r.get("name") in (None, "", "-") else r["name"])          # some rows say "unknown"
    return out


def numbering(known) -> tuple:
    """Publishers name supporting files after the article. What each ACS prefix stands for is learned from the tabulated files, and all rules are tested on them."""
    seen, ok = defaultdict(Counter), Counter(); rows = {(r, d) for r, d, _ in known.values() if d}
    for r, d in rows:
        if (m := ACS.match(r.lower())) and m[2] in d: seen[m[1]][d.replace(m[2], "#")] += 1
    acs = {k: v.most_common(1)[0][0] for k, v in seen.items() if v.most_common(1)[0][1] >= 2 and v.most_common(1)[0][1] >= 0.9 * sum(v.values())}
    def guess(stem):
        if m := RSC.match(stem.lower()): return "10.1039/" + m[1]
        if (m := ACS.match(stem.lower())) and m[1] in acs: return acs[m[1]].replace("#", m[2])
        if m := OLD.match(stem.lower()): return "10.1021/" + m[1]
    for r, d in rows:
        if g := guess(r): ok["tested"] += 1; ok["right"] += g == d
    return guess, dict(tested=ok["tested"], right=ok["right"])


SAME_CELL = 1e-4          # a supplied file and an entry of the Crystallography Open Database are one deposition only if their cells are the same number for number; relatives with another linker come within 0.1 %


@functools.lru_cache
def entries() -> dict:
    """{refcode: the entry of the Crystallography Open Database for this crystal}, from bin/cod_check.py. Another number of the same family can be another framework from another paper."""
    from .evidence import compared
    return {k: e for k, e in compared().items() if REFCODE.match(k) and e["doi"] and e["cell_differs_by"] <= SAME_CELL}


def looked_up(stem, code) -> tuple:
    """(DOI, how it is known) from what config/screen.yaml lists, how other publishers name files and refcodes whose paper was looked up one by one, and from entries of the Crystallography Open Database."""
    for a, b in cfg().get("article_names") or ():
        if m := re.match(a, stem.lower()): return b.format(*m.groups()), "the file is named after the article, and OpenAlex lists an article under this number"
    if code and (x := (cfg().get("papers_of_refcodes") or {}).get(code[:6])): return x["doi"].lower(), f"refcode {code[:6]} was looked up by hand: {x['how']}"
    if code and (e := entries().get(code)): return e["doi"], f"the Crystallography Open Database's entry {e['entry']} has the same cell, metals, and carbon and nitrogen per metal"
    return None, None


def sha(p) -> str:
    with open(p, "rb") as f: return hashlib.file_digest(f, "sha256").hexdigest()


def reference(stem) -> str | None:
    """The CSD refcode a file is named after."""
    m = REFCODE.match(stem); return m[1].upper() if m else None


def find(root) -> dict:
    """Registry of the collections, one row per source file, and the discovery log."""
    root = Path(root).resolve(); t0 = time.time(); tree, left = walk(root); at = boundaries(root, tree); ids, reg, rows = Counter(d.name for d in at), [], []
    tab = {d: tables(d) for d in at}; known = {k: v for t in tab.values() for k, v in t.items()}; by_ref = {}
    for r, doi, name in known.values():
        if doi and (c := reference(r)): by_ref.setdefault(c, (doi, name))
    guess, rule = numbering(known); weak = {d.lower(): x for d, x in (cfg().get("no_proof_of_synthesis") or {}).items()}
    for d, r in at.items():
        name = d.name if ids[d.name] == 1 else "_".join(d.relative_to(root).parts) or d.name; r = r or {}
        reg.append(dict(id=name, display_name=r.get("name", name), directory=str(d.relative_to(root)), database_version=r.get("version", "unknown"), licence=r.get("licence", "not stated"), provenance="unresolved" if not r or r.get("unresolved") else "resolved",
                        evidence=r.get("unresolved") or r.get("provenance") or "No file in the folder says where these structures come from; the folder is given as the source.", documents=", ".join(tree[d][1])[:300] or None, cifs=0))
        for q, (cifs, _) in tree.items():
            if q != d and d not in q.parents: continue
            part = "" if q == d else str(q.relative_to(d)); is_in = lambda k: part == k or part.startswith(k + "/"); say = next((v for k, v in (r.get("models") or {}).items() if is_in(k)), None)
            what = next((v for k, v in (r.get("parts") or {}).items() if k == "" or is_in(k)), None); label = "charged" if any(is_in(k) for k in r.get("charged", ())) else "neutral" if any(is_in(k) for k in r.get("neutral", ())) else None
            for f in cifs:
                stem = re.sub(r"\.cif(\.gz)?$", "", f, flags=re.I); ref, doi, common = tab[d].get(stem) or (None, None, None); code = reference(ref or stem); how = None
                if doi: how = "its collection's table names the paper"
                elif code and code in by_ref: doi, common = by_ref[code]; how = f"CoRE MOF 2024's table names the paper for refcode {code}"
                elif g := guess(stem): doi = g; how = "the file is named after the article's supporting information" + (f", a rule that is right for {rule['right']} of {rule['tested']} tabulated files" if rule["tested"] else "")
                else: doi, how = looked_up(stem, code)
                if r.get("hypothetical"): made, why = "hypothetical", r["hypothetical"]
                elif say: made, why = "unknown", say
                elif doi in weak: made, why = weak[doi]["made"], f"The file belongs to {doi}, which {weak[doi]['what']}. It is no proof that this framework was made."
                elif doi: made, why = "made", f"The crystal structure was reported in {doi}; {how}."
                elif m := re.match(r"COD_(\d+)", stem): made, why, ref = "made", f"Crystallography Open Database entry {m[1]}, a published crystal structure.", m[0]
                elif code and "CSD" in f"{r.get('name', '')} {r.get('provenance', '')}": made, why = "unknown", f"Named after CSD refcode {code}. The paper was not identified here, and an entry in a database alone is not taken as proof of synthesis."
                else: made, why = "unknown", "Nothing supplied with the file says whether it was made."
                rows.append(dict(path=str((q / f).relative_to(root)), dataset=name, part=part, name=f, ref=code or ref or stem, doi=doi, made=made, evidence=why, label=";".join(x for x in (label or (r.get("charged_names") and ("framework charged" if r["charged_names"] in f else "framework uncharged")), what, common and f"named {common}") if x) or None))
        reg[-1]["cifs"] = sum(x["dataset"] == name for x in rows)
    with ThreadPoolExecutor(8) as ex: hashes = list(ex.map(lambda r: sha(root / r["path"]), rows))
    for r, h in zip(rows, hashes): s = os.stat(root / r["path"]); r.update(sha=h, size=s.st_size, mtime=int(s.st_mtime))
    return dict(root=str(root), datasets=reg, files=rows, log=dict(directories_searched=len(tree), left_out=left, article_numbering_rule=rule, seconds=round(time.time() - t0, 1)))


def changes(old, new) -> dict:
    """Source files added, removed or changed since the last run."""
    a, b = {r["path"]: r["sha"] for r in old}, {r["path"]: r["sha"] for r in new}
    return dict(added=sorted(b.keys() - a.keys()), removed=sorted(a.keys() - b.keys()), changed=sorted(k for k in a.keys() & b.keys() if a[k] != b[k]))
