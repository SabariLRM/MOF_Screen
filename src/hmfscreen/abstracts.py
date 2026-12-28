"""Stage 3a: what does each framework's own source paper say about its stability?

Every database entry carries the DOI of the paper that reported it. The abstracts are
fetched from PubMed, or from OpenAlex where PubMed has none, and searched for stated pH ranges and water stability. Matches are
candidates: each one used in config/stability.yaml was read and entered by hand.
"""
from __future__ import annotations
import json, re, time, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
from . import db, prov

EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
OUT = prov.ROOT / "data/abstracts/pubmed.json"
CUE = re.compile(r"(pH\s*(?:=|of|range|values?|from|[0-9<>])|acid(?:ic|s)?[ -](?:and|or|solution|condition|stab|resist|media|medium)|"
                 r"(?:water|hydrolytic|hydrolytically|chemical|chemically|moisture|aqueous|hydro)[ -]?(?:stab|resist|sensitiv)|stab\w+ in (?:water|aqueous|acid|boiling))", re.I)


def post(tool, **kw) -> bytes:
    data = urllib.parse.urlencode(kw).encode()
    for k in range(4):
        try:
            with urllib.request.urlopen(EU + tool, data=data, timeout=60) as r: return r.read()
        except Exception:
            if k == 3: raise
            time.sleep(2 * (k + 1))


def fetch(dois):
    got = json.loads(OUT.read_text()) if OUT.exists() else {}
    todo = [d for d in dois if d.lower() not in got]
    for s in range(0, len(todo), 60):
        chunk = todo[s:s + 60]
        ids = json.loads(post("esearch.fcgi", db="pubmed", retmode="json", retmax=200, term=" OR ".join(f'"{d}"[AID]' for d in chunk)))["esearchresult"]["idlist"]
        time.sleep(0.4)
        if ids:
            for a in ET.fromstring(post("efetch.fcgi", db="pubmed", retmode="xml", id=",".join(ids))).iter("PubmedArticle"):
                doi = next((x.text.lower() for x in a.iter("ArticleId") if x.get("IdType") == "doi" and x.text), None)
                if doi and doi not in got:
                    got[doi] = dict(pmid=a.findtext(".//PMID"), title="".join(a.find(".//ArticleTitle").itertext()),
                                    year=a.findtext(".//PubDate/Year"), abstract=" ".join("".join(x.itertext()) for x in a.iter("AbstractText")) or None)
        for d in chunk: got.setdefault(d.lower(), None)
        time.sleep(0.4)
    OUT.parent.mkdir(parents=True, exist_ok=True); prov.write_json(OUT, got)
    return got


def openalex(got, dois):
    """Fill the gaps. OpenAlex stores an abstract as word positions; they are put back in order."""
    todo = [d for d in dois if not (got.get(d.lower()) or {}).get("abstract") and not (got.get(d.lower()) or {}).get("openalex_tried")]
    for s in range(0, len(todo), 40):
        q = urllib.parse.urlencode(dict(filter="doi:" + "|".join(d.lower() for d in todo[s:s + 40]), select="doi,title,publication_year,abstract_inverted_index", **{"per-page": 50}))
        with urllib.request.urlopen("https://api.openalex.org/works?" + q, timeout=60) as r: res = json.loads(r.read())["results"]
        for w in res:
            d = w["doi"].split("doi.org/")[1].lower(); ix = w["abstract_inverted_index"]
            text = " ".join(t for _, t in sorted((p, t) for t, ps in ix.items() for p in ps)) if ix else None
            got[d] = dict(pmid=(got.get(d) or {}).get("pmid"), title=re.sub("<[^>]+>", "", w["title"] or ""), year=w["publication_year"], abstract=text, source="OpenAlex", openalex_tried=True)
        for d in todo[s:s + 40]: got[d.lower()] = dict(got.get(d.lower()) or dict(pmid=None, title="", year=None, abstract=None), openalex_tried=True)
        time.sleep(0.3)
    prov.write_json(OUT, got)
    return got


def sentences(text):
    return [s for s in re.split(r"(?<=[.!?])\s+(?=[A-Z(])", text or "") if CUE.search(s)]


def main(args):
    t = db.table(); dois = sorted({d.strip() for d in t.DOI.dropna() if d.strip().startswith("10.")})
    got = openalex(fetch(dois), dois); rows = {}
    for i, d in t.DOI.items():
        r = got.get(str(d).strip().lower())
        rows[i] = dict(doi=str(d), found=bool(r), has_abstract=bool(r and r["abstract"]), statements=sentences((r["title"] + ". " + (r["abstract"] or "")) if r else ""))
    n = dict(frameworks=len(rows), dois=len(dois), dois_in_pubmed=sum(bool((got.get(d.lower()) or {}).get("pmid")) for d in dois), dois_with_abstract=sum(bool((got.get(d.lower()) or {}).get("abstract")) for d in dois),
             frameworks_with_statement=sum(bool(r["statements"]) for r in rows.values()))
    prov.write_record(prov.ROOT / "results/abstracts.json", stage="s3_stability", command="bin/run.py abstracts", tool="NCBI E-utilities (PubMed) and OpenAlex",
        tool_version="esearch/efetch; works API", inputs=["data/abstracts/pubmed.json", "src/hmfscreen/abstracts.py"], output=dict(counts=n, frameworks=rows))
    print(n)
