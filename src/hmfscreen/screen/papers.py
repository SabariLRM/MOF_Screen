"""What the abstract of a framework's own paper says about water, acid, pH and changes of its shape.

This is a pointer for the reader and never a verdict: a pattern search cannot tell a tested framework from a mentioned one.
Only statements that someone has read stand in config/stability.yaml, and only those reach check G. The abstracts come from
PubMed and, where it has none, from OpenAlex; nothing but the DOI is sent. A paper without an abstract, or a service that does not
answer, leaves the pointer empty.
"""
from __future__ import annotations
import json, re, time, urllib.request
from .. import abstracts, prov
from .settings import say

CACHE = prov.ROOT / "data/abstracts/screen.json"          # not in git: other people's texts
DASH = r"\s*(?:-|–|—|−|to|and|through|~)\s*"
RANGE = re.compile(rf"pH\s*(?:(?:values?|ranges?|ranging|vary\w*|in|the|of|from|between|with|a|wide|broad|=|:|~|≈)\s*){{0,5}}(?:pH\s*=?\s*)?(\d{{1,2}}(?:\.\d+)?){DASH}(?:pH\s*=?\s*)?(\d{{1,2}}(?:\.\d+)?)(?!\.?\d|\s*(?:h\b|days?|°))", re.I)
STABLE = r"(?:stab\w+|toleran\w+|robust\w*|resist\w+|intact|surviv\w+)"
SAYS = (("unstable in water", r"(?:unstable|not stable|instability|decompos\w*|degrad\w*|collaps\w*|dissol\w*|hydroly[sz]\w*|poor(?:ly)? (?:water )?stab\w*)[^.;]{0,60}\b(?:water|aqueous|moisture|humid\w*|hydrolysis)\b|(?:water|moisture)[ -](?:sensitive|unstable)"),
        ("stable in boiling water", r"boiling water|hot water"), ("stable in water", rf"(?:water|hydrolytic\w*|moisture|aqueous)[ -]{STABLE}|{STABLE} (?:\w+ ){{0,3}}(?:in|toward\w*|against|to) (?:\w+ ){{0,2}}(?:water|moisture|aqueous)"),
        ("acid mentioned", rf"\bacid[ -]{STABLE}|{STABLE} (?:\w+,? ){{0,4}}(?:in|to|toward\w*|against) (?:\w+,? ){{0,3}}(?:acid\w*|HCl)\b|acid[- ](?:and|or)[- ](?:base|alkali\w*)[- ]{STABLE}|acidic and basic|strong acids?|\bHCl (?:aqueous )?solution"),
        ("chemically stable, without a medium", r"chemical(?:ly)? (?:stab\w+|robust\w*)"),
        ("changes of its shape mentioned", r"\bbreathing\b|\bgate[- ]?(?:open|clos)\w*|stimuli[- ]responsive|soft porous|negative gas adsorption|reversible contraction|framework flexibility|(?:structural|phase|structure) (?:transformation|transition|change|contraction)s?\b"
         r"|flexible (?:[\w()-]+ ){0,3}(?:frameworks?|MOFs?|PCPs?|structures?|polymers?)\b|flexibility of (?:[\w()-]+ ){0,4}(?:frameworks?|MOFs?|PCPs?)\b"))
SPARED = re.compile(r"(?:shield|protect|prevent|avoid|suppress|resist|against|without|\bno\b|\bnot\b)[^.;]{0,60}$", re.I)          # "shields the clusters from degradation by water" is no instability


def hints(text) -> str | None:
    """The kinds of statement found, and every pH range."""
    t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", text or "")); out = [n for n, p in SAYS if any(n != "unstable in water" or not SPARED.search(t[:m.start()]) for m in re.finditer(p, t, re.I))]
    if "stable in boiling water" in out and "stable in water" in out: out.remove("stable in water")
    if len(out) > 1 and "chemically stable, without a medium" in out: out.remove("chemically stable, without a medium")
    pH = [(float(a), float(b)) for a, b in RANGE.findall(t)]; out += [f"pH {min(p):g} to {max(p):g}" for p in dict.fromkeys(pH) if max(p) <= 14 and p[0] != p[1]]; one = sorted({float(x) for x in re.findall(r"pH\s*(?:=|of|:|<|>|≈|~)?\s*(\d{1,2}(?:\.\d+)?)\b", t)} - {x for p in pH for x in p}); return "; ".join(out + [f"pH {x:g}" for x in one if x <= 14]) or None


def fetch(dois, seconds=1800) -> dict:
    """Title and abstract of each paper that is not in the cache yet. Stops at the time limit or when a service stops answering, and keeps what it has."""
    got = json.loads(CACHE.read_text()) if CACHE.exists() else {}; old = json.loads(abstracts.OUT.read_text()) if abstracts.OUT.exists() else {}; dois = sorted({d.lower() for d in dois if d}); end = time.time() + seconds
    for d in dois:
        if d not in got and (old.get(d) or {}).get("abstract"): got[d] = dict(title=old[d]["title"], year=old[d]["year"], abstract=old[d]["abstract"], source=old[d].get("source", "PubMed"))
    def rounds(todo, size, ask, name):
        for k in range(0, len(todo), size):
            if time.time() > end: say(f"papers: stopped at the time limit, {len(todo) - k:,} left for {name}"); return
            try: ask(todo[k:k + size])
            except Exception as e: say(f"papers: {name} stopped answering ({type(e).__name__}); {len(todo) - k:,} left"); return
            time.sleep(0.4)
    def pubmed(chunk):
        ids = json.loads(abstracts.post("esearch.fcgi", db="pubmed", retmode="json", retmax=200, term=" OR ".join(f'"{d}"[AID]' for d in chunk)))["esearchresult"]["idlist"]; time.sleep(0.4)
        for a in abstracts.ET.fromstring(abstracts.post("efetch.fcgi", db="pubmed", retmode="xml", id=",".join(ids))).iter("PubmedArticle") if ids else ():
            d = next((x.text.lower() for x in a.iter("ArticleId") if x.get("IdType") == "doi" and x.text), None); text = " ".join("".join(x.itertext()) for x in a.iter("AbstractText"))
            if d in chunk and text: got[d] = dict(title="".join(a.find(".//ArticleTitle").itertext()), year=a.findtext(".//PubDate/Year"), abstract=text, source="PubMed")
        for d in chunk: got.setdefault(d, dict(abstract=None, source=None))
    def openalex(chunk):
        q = abstracts.urllib.parse.urlencode(dict(filter="doi:" + "|".join(chunk), select="doi,title,publication_year,abstract_inverted_index", **{"per-page": 50}))
        with urllib.request.urlopen("https://api.openalex.org/works?" + q, timeout=60) as r: res = json.loads(r.read())["results"]
        for w in res:
            d, ix = w["doi"].split("doi.org/")[1].lower(), w["abstract_inverted_index"]
            if d in chunk and ix: got[d] = dict(title=re.sub("<[^>]+>", "", w["title"] or ""), year=w["publication_year"], abstract=" ".join(x for _, x in sorted((p, x) for x, ps in ix.items() for p in ps)), source="OpenAlex")
        for d in chunk: got[d] = dict(got[d], asked_openalex=True)
    try:
        rounds([d for d in dois if d not in got], 60, pubmed, "PubMed"); rounds([d for d in dois if d in got and not got[d]["abstract"] and not got[d].get("asked_openalex")], 40, openalex, "OpenAlex")
    finally: CACHE.parent.mkdir(parents=True, exist_ok=True); prov.write_json(CACHE, got)
    return got


def pointers(dois) -> dict:
    """{doi: what its abstract mentions} from the cache alone."""
    got = json.loads(CACHE.read_text()) if CACHE.exists() else {}; return {d: f"{h} ({got[d.lower()]['source']} abstract, pattern search, not read)" for d in dois if d and (got.get(d.lower()) or {}).get("abstract") and (h := hints(f"{got[d.lower()].get('title') or ''}. {got[d.lower()]['abstract']}"))}
