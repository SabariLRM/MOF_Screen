"""Which CIFs are copies of one framework?

Published evidence belongs to a framework, not to a file. The database's MOFid is missing for
220 entries, so copies are recognised from the bond graph: every atom is labelled by its
element and, for carbon and nitrogen, its hydrogen count, and the labels are refined by those
of the neighbours until nothing changes. The shares of the final labels do not depend on the
choice of cell. Two entries are copies if these shares, the topology and the interpenetration
agree. Hydrogen on oxygen is ignored, because the database often lacks a node's protons.
"""
from __future__ import annotations
import functools, hashlib, json
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from . import db, prov
from .framework import Framework


def signature(f: Framework) -> str:
    heavy = [i for i in range(f.n) if f.sym[i] != "H"]; h = lambda *x: hashlib.sha1("|".join(map(str, x)).encode()).hexdigest()[:16]
    c = {i: h(f.sym[i], f.count(i, "H") if f.sym[i] in "CN" else "") for i in heavy}; kinds = 0
    while len(set(c.values())) > kinds:                    # refine until the number of distinct environments stops growing
        kinds = len(set(c.values())); c = {i: h(c[i], *sorted(c[j] for j, _ in f.nb[i] if f.sym[j] != "H")) for i in heavy}
    n = Counter(c.values()); return h(*sorted(f"{k}:{v / len(heavy):.6f}" for k, v in n.items()))


def one(cid):
    try: return cid, signature(Framework(prov.ROOT / db.cif(cid)))
    except Exception: return cid, None


@functools.lru_cache
def groups() -> dict:
    """coreid -> every entry that is a copy of the same framework, itself included."""
    s = prov.load("results/identity.json")["signatures"]; t = db.table(); g = defaultdict(list)
    for i, x in s.items(): g[(x or i, t.loc[i, "topology"], t.loc[i, "catenation"])].append(i)
    return {i: sorted(v) for v in g.values() for i in v}


def spread(by_coreid: dict) -> dict:
    """The same evidence, given to every copy of each listed framework. An entry's own evidence wins."""
    out = {j: v for i, v in by_coreid.items() for j in groups()[i]}; out.update(by_coreid); return out


def main(args):
    h = prov.hashes([f"{db.BASE}/ASR_data_SI_20250204.csv", f"{db.BASE}/ION_data_SI_20250204.csv", "src/hmfscreen/framework.py", "src/hmfscreen/identity.py"])
    with ProcessPoolExecutor(7) as ex: s = dict(ex.map(one, list(db.table().index), chunksize=8))
    prov.write_record(prov.ROOT / "results/identity.json", stage="s1c_identity", command="bin/run.py identity", tool="hmfscreen.identity", tool_version=prov.sha256(__file__)[:12], inputs=h, output=dict(signatures=s))
    groups.cache_clear(); g = {tuple(v) for v in groups().values()}; print(json.dumps(dict(entries=len(s), frameworks=len(g), with_copies=sum(len(v) > 1 for v in g), no_signature=sum(x is None for x in s.values()))))
