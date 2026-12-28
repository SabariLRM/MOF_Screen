"""Settings of the screen command: config/screen.yaml, with the original pipeline's thresholds beside it."""
from __future__ import annotations
import functools, hashlib, inspect, json, sys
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
    f = lambda p: prov.sha256(p.__file__) if inspect.ismodule(p) else inspect.getsource(p) if inspect.isfunction(p) or inspect.isclass(p) else prov.sha256(p) if isinstance(p, Path) else p
    return hashlib.sha256(json.dumps([f(p) for p in parts], sort_keys=True, default=str).encode()).hexdigest()[:16]


def say(*x) -> None: print(*x, file=sys.stderr, flush=True)
