"""Settings of the screen command: config/screen.yaml, with the original pipeline's thresholds beside it."""
from __future__ import annotations
import datetime as dt, functools, hashlib, inspect, json, sys
from pathlib import Path
import yaml
from .. import prov

FILE = prov.ROOT / "config/screen.yaml"
KINDS = prov.KINDS | {"judgement_call"}
CASES = {"A": "A_as_received", "B": "B_neutralised"}          # the original pipeline's names of the two feeds


@functools.lru_cache
def cfg() -> dict:
    return yaml.safe_load(FILE.read_text())


def limit(name) -> dict:
    """A threshold of this command. One without a kind or a justification raises, as in prov.threshold()."""
    t = cfg()["thresholds"][name]
    if t.get("kind") not in KINDS: raise ValueError(f"threshold {name}: inadmissible kind {t.get('kind')!r}")
    if not t.get("justification"): raise ValueError(f"threshold {name}: no justification")
    return t


def key(*parts) -> str:
    """Short hash of whatever a result depends on: modules, functions and files count by their content, everything else by value."""
    f = lambda p: prov.sha256(p.__file__) if inspect.ismodule(p) else inspect.getsource(inspect.unwrap(p)) if callable(p) else prov.sha256(p) if isinstance(p, Path) else p
    return hashlib.sha256(json.dumps([f(p) for p in parts], sort_keys=True, default=plain).encode()).hexdigest()[:16]


def plain(x):
    """What JSON cannot write but a key may contain. Anything else is refused: its text could hold a memory address, and the key would change with every start."""
    if isinstance(x, (dt.date, dt.datetime)): return x.isoformat()
    if isinstance(x, (set, frozenset)): return sorted(x)
    if isinstance(x, Path): return str(x)
    if hasattr(x, "tolist"): return x.tolist()
    raise TypeError(f"{type(x).__name__} cannot be part of a key")


def say(*x) -> None: print(*x, file=sys.stderr, flush=True)
