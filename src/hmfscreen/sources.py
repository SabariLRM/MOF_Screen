"""Are the literature values copied correctly? bin/run.py sources FOLDER_WITH_THE_PAPERS

config/sources.yaml names each supplied paper and its hash. Every number in the benchmark and
literature tables marked `from: text` is searched for in that paper's own text, and the numbers
of one entry must stand close together, so a value copied from another table would show. Values
printed inside a figure or read off an axis cannot be checked this way and are only counted.
"""
from __future__ import annotations
import html, json, re, subprocess, sys, zipfile
from pathlib import Path
from . import prov

BLOCKS = ("properties", "uptake_mg_g", "initial_g_L", "alpha", "alpha_sd", "uptake_ratio", "measured", "parent_measured", "fitted", "with_sugars", "mixture_points", "printed", "capacity_mg_g", "takes_sugar_mg_g", "removed_percent", "recovered_percent")


def resolve(r) -> dict:
    """A table row with the DOI, access level and file name of its paper filled in."""
    s = prov.cfg("sources").get(r.get("src"), {}); return dict(r, doi=r.get("doi") or s.get("doi"), access=r.get("access") or s.get("access"), file=s.get("file"))


def lines(path) -> list:
    """The numbers on each line of the file, laid out as on the page."""
    if path.suffix == ".docx":
        with zipfile.ZipFile(path) as z: x = z.read("word/document.xml").decode()
        t = [html.unescape(re.sub(r"<[^>]+>", "", p)) for p in re.split(r"</w:p>|</w:tc>", x)]
    else: t = subprocess.run(["pdftotext", "-layout", str(path), "-"], capture_output=True, text=True, check=True).stdout.splitlines()
    return [{float(n) for n in re.findall(r"\d+(?:\.\d+)?", l)} for l in t]


def numbers(x) -> list:
    """Every number in a block. Small constants are printed as a mantissa and a power of ten; the mantissa is looked for."""
    if isinstance(x, bool) or x is None or isinstance(x, str): return []
    if isinstance(x, (int, float)): return [abs(float(x)) if x == 0 or abs(x) >= 1e-3 else float(f"{abs(x):e}".split("e")[0])]
    return [n for v in (x.values() if isinstance(x, dict) else x) for n in numbers(v)]


def span(want, page) -> int | None:
    """Fewest consecutive lines holding all the numbers wanted, or None if one of them is nowhere."""
    want = set(want); at = {n: [i for i, l in enumerate(page) if n in l] for n in want}
    if not all(at.values()): return None
    hits = sorted((i, n) for n, v in at.items() for i in v); best, have, lo = len(page), {}, 0
    for i, n in hits:
        have[n] = have.get(n, 0) + 1
        while len(have) == len(want):
            j, m = hits[lo]; best = min(best, i - j + 1); have[m] -= 1; lo += 1
            if not have[m]: del have[m]
    return best


def main(args):
    if not args: sys.exit("usage: bin/run.py sources FOLDER_WITH_THE_PAPERS")
    h = prov.hashes(["config/sources.yaml", "config/benchmark.yaml", "config/literature.yaml", "src/hmfscreen/sources.py"]); d = Path(args[0]).expanduser(); S = prov.cfg("sources"); B, L = prov.cfg("benchmark"), prov.cfg("literature")
    wrong = [s["file"] for s in S.values() if not (d / s["file"]).exists() or prov.sha256(d / s["file"]) != s["sha256"]]; page = {k: lines(d / s["file"]) for k, s in S.items() if s["file"] not in wrong}; rows, unread = [], 0
    for table, R in (("benchmark", B["frameworks"] + B["references_not_mofs"]), *L.items()):
        for r in R:
            name = r.get("name") or r["adsorbent"]
            for b in BLOCKS:
                src = r.get(b + "_src") or (r.get("initial_by") if b == "initial_g_L" and r.get("initial_by") else r.get("src") or r.get("quoted_by")); how = r.get(b + "_from") or r.get("from"); n = numbers(r.get(b))
                if not n: continue
                if how != "text" or src not in page: unread += len(n); continue
                s = span(n, page[src]); rows.append(dict(table=table, name=name, block=b, src=src, numbers=n, lines=s, missing=None if s else [x for x in sorted(set(n)) if not any(x in l for l in page[src])]))
    out = dict(files=len(S), wrong_hash=wrong, printed_values=sum(len(r["numbers"]) for r in rows), found=sum(len(r["numbers"]) - len(r["missing"] or []) for r in rows), missing=[r for r in rows if r["missing"]], widest_entry_lines=max(r["lines"] or 0 for r in rows), not_checkable_as_text=unread, entries=rows)
    prov.write_record(prov.ROOT / "results/sources.json", stage="s0b_sources", command="bin/run.py sources FOLDER", tool="pdftotext; hmfscreen.sources", tool_version=subprocess.run(["pdftotext", "-v"], capture_output=True, text=True).stderr.split("\n")[0], inputs=h, output=out)
    print(json.dumps({k: v for k, v in out.items() if k != "entries"}, indent=1)); print("entries spread over more than 25 lines:", [(r["table"], r["name"], r["block"], r["lines"]) for r in rows if (r["lines"] or 0) > 25])
