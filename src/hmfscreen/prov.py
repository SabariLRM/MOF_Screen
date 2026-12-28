"""Provenance records, input hashing, typed thresholds and the one-job lock.

A record is written only through write_record(), which refuses one that lacks a
reproducing command, a tool version, input hashes or a falsification statement.
"""
from __future__ import annotations
import contextlib, datetime as dt, fcntl, gzip, hashlib, json, os, tempfile
from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parents[2]
KINDS = {"physical_boundary", "regulatory", "model_boundary", "from_structure"}
REQUIRED = ("stage", "command", "tool", "tool_version", "inputs", "output", "falsified_if")


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def digest(path) -> str:
    """Hash of what an input says. A record counts by its output alone, so re-running a
    stage that gives the same answer does not make everything downstream look stale.
    `config/x.yaml#a/b` is one entry of a file, without the prose that justifies it; items of
    a list are found by their name."""
    path, _, key = str(path).partition("#"); p = ROOT / path
    if key:
        d = yaml.safe_load(p.read_text())
        for k in key.split("/"): d = d[k] if isinstance(d, dict) else next(x for x in d if x["name"] == k)
        return hashlib.sha256(json.dumps({k: v for k, v in d.items() if k != "justification"} if isinstance(d, dict) else d, sort_keys=True).encode()).hexdigest()
    if p.suffix == ".json" and p.parent == ROOT / "results":
        rec = json.loads(p.read_text())
        if "output" in rec: return hashlib.sha256(json.dumps(rec["output"], sort_keys=True).encode()).hexdigest()
    return sha256(p)


def hashes(paths) -> dict:
    """Input hashes, taken when a stage starts."""
    return {str(k): digest(k) for k in paths}


def cfg(name: str) -> dict:
    return yaml.safe_load((ROOT / "config" / f"{name}.yaml").read_text())


def threshold(name: str) -> dict:
    """A threshold with its kind and justification; undeclared ones raise."""
    t = cfg("thresholds")[name]
    if t.get("kind") not in KINDS:
        raise ValueError(f"threshold {name}: inadmissible kind {t.get('kind')!r}")
    if not t.get("justification"):
        raise ValueError(f"threshold {name}: no justification")
    return t


def write_json(path, obj) -> None:
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent, suffix=".tmp")
    with os.fdopen(fd, "w") as f:
        json.dump(obj, f, indent=1, default=float, allow_nan=False)
    os.replace(tmp, path); os.chmod(path, 0o644)


def write_record(path, *, stage, command, tool, tool_version, inputs, output, **extra) -> dict:
    """inputs: hashes() taken when the stage started, or a list of paths for an instant stage."""
    now = hashes(inputs)
    if isinstance(inputs, dict) and (moved := [k for k in inputs if inputs[k] != now[k]]):
        raise StaleRecord(f"{', '.join(moved)} changed while {stage} was running; its record was not written")
    rec = dict(stage=stage, command=command, tool=tool, tool_version=tool_version,
               inputs=now, output=output, falsified_if=cfg("stages")[stage]["falsified_if"],
               written_at=dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), **extra)
    missing = [k for k in REQUIRED if not rec.get(k) and rec.get(k) != {}]
    if missing:
        raise ValueError(f"record for {stage} lacks {missing}")
    write_json(path, rec)
    return rec


class StaleRecord(RuntimeError):
    pass


def stale(path) -> list[str]:
    """Inputs of a record whose content is no longer what it was computed from."""
    rec = json.loads((ROOT / path).read_text())
    return [k for k, h in rec["inputs"].items() if not (ROOT / k.partition("#")[0]).exists() or digest(k) != h]


def load(path) -> dict:
    """A record's output, refused if anything it was computed from has changed."""
    s = stale(path)
    if s: raise StaleRecord(f"{path} was computed from a different {', '.join(s)}; re-run its stage")
    return json.loads((ROOT / path).read_text())["output"]


def keep_raw(path, text: str) -> dict:
    """Retain a tool's raw output, compressed, and return where it is and its hash."""
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(text.encode(), mtime=0))
    return dict(path=str(path.relative_to(ROOT)), sha256=sha256(path))


def read_raw(raw: dict) -> str:
    """Retained raw output, refused if the file is not the one that was recorded."""
    if sha256(ROOT / raw["path"]) != raw["sha256"]: raise StaleRecord(f"{raw['path']} is not the retained file")
    return gzip.decompress((ROOT / raw["path"]).read_bytes()).decode()


@contextlib.contextmanager
def exclusive(job: str):
    """One expensive job at a time. A second one is refused, never queued."""
    p = ROOT / "results/.expensive.lock"; p.parent.mkdir(exist_ok=True)
    with open(p, "a+") as f:
        try: fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            f.seek(0); raise SystemExit(f"refused: {f.read().strip() or 'another expensive job'} is running")
        f.truncate(0); f.write(f"{job} (pid {os.getpid()})"); f.flush()
        yield
