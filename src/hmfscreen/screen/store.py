"""Where the screen command keeps what it has computed, so that nothing is computed twice.

One SQLite file. A result is stored under what it was computed for and the stage's name, together with a key that hashes
the code, settings and tool versions behind it. A result whose key differs is computed again. Structures are named by the
hash of their cleaned atoms, so a changed CIF cannot be mistaken for the one screened before.
"""
from __future__ import annotations
import contextlib, json, signal, sqlite3, time, zlib
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from concurrent.futures.process import BrokenProcessPool
from pathlib import Path
from .settings import say

FILE = ("path", "dataset", "part", "name", "size", "mtime", "sha", "ref", "doi", "made", "evidence", "label")
pack = lambda x: zlib.compress(json.dumps(x, separators=(",", ":"), default=float).encode(), 6)
unpack = lambda b: json.loads(zlib.decompress(b))


class Store:
    def __init__(self, path):
        self.path = Path(path); self.path.parent.mkdir(parents=True, exist_ok=True); self.db = sqlite3.connect(self.path, timeout=120); self.db.execute("PRAGMA journal_mode=WAL"); self.db.execute("PRAGMA synchronous=NORMAL")
        self.db.executescript(f"CREATE TABLE IF NOT EXISTS file({', '.join(FILE)}, PRIMARY KEY(path)); CREATE TABLE IF NOT EXISTS rec(id TEXT, stage TEXT, key TEXT, body BLOB, cif BLOB, PRIMARY KEY(id, stage)); CREATE INDEX IF NOT EXISTS by_stage ON rec(stage, id, key);")
    def files(self) -> list: return [dict(zip(FILE, r)) for r in self.db.execute(f"SELECT {', '.join(FILE)} FROM file ORDER BY path")]
    def set_files(self, rows):
        """Replace the list of source files in one step. Results stay: they belong to contents, not to names."""
        with self.db: self.db.execute("DELETE FROM file"); self.db.executemany(f"INSERT INTO file VALUES({', '.join('?' * len(FILE))})", ([r.get(k) for k in FILE] for r in rows))
    def put(self, stage, rows):
        with self.db: self.db.executemany("INSERT OR REPLACE INTO rec VALUES(?, ?, ?, ?, ?)", ((i, stage, k, pack({a: b for a, b in d.items() if a != "cif"}), zlib.compress(d["cif"].encode(), 6) if d.get("cif") else None) for i, k, d in rows))
    def keys(self, stage) -> dict: return dict(self.db.execute("SELECT id, key FROM rec WHERE stage=?", (stage,)))
    def get(self, stage, i): r = self.db.execute("SELECT body FROM rec WHERE id=? AND stage=?", (i, stage)).fetchone(); return unpack(r[0]) if r else None
    def cif(self, i) -> str: return zlib.decompress(self.db.execute("SELECT cif FROM rec WHERE id=? AND stage='structure'", (i,)).fetchone()[0]).decode()
    def all(self, stage, only=None):
        """Every result of a stage, as (id, dict). only: a set of ids."""
        for i, b in self.db.execute("SELECT id, body FROM rec WHERE stage=?", (stage,)):
            if only is None or i in only: yield i, unpack(b)


OPEN: dict = {}
def reader(path) -> Store:
    """A worker's own connection, opened once."""
    if path not in OPEN: OPEN[path] = Store(path)
    return OPEN[path]


class TookTooLong(Exception): pass


@contextlib.contextmanager
def limit(seconds):
    def stop(*_): raise TookTooLong()
    old = signal.signal(signal.SIGALRM, stop); signal.setitimer(signal.ITIMER_REAL, seconds)
    try: yield
    finally: signal.setitimer(signal.ITIMER_REAL, 0); signal.signal(signal.SIGALRM, old)


def guarded(work, seconds, job):
    """A failure of the tool, a crash or a time limit is not a result about the structure: it is reported as not assessed."""
    t = time.time()
    try:
        with limit(seconds): r = work(job)
    except TookTooLong: r = dict(not_assessed=f"stopped after {seconds:g} s")
    except Exception as e: r = dict(not_assessed=f"{type(e).__name__}: {str(e)[:200]}")
    return dict(r, seconds=round(time.time() - t, 2))


def spread(work, jobs, workers, seconds):
    """Yield (id, result) for jobs = [(id, argument)] as they finish. A job that takes its worker down is tried once more alone, then given up."""
    left, alone = dict(jobs), []
    while left:
        ex = ProcessPoolExecutor(min(workers, len(left))); run, todo = {}, iter(list(left.items()))
        try:
            for i, a in todo:
                run[ex.submit(guarded, work, seconds, a)] = i
                if len(run) >= 4 * workers:
                    for f in wait(run, return_when=FIRST_COMPLETED)[0]: i = run.pop(f); r = f.result(); left.pop(i); yield i, r
            while run:
                for f in wait(run, return_when=FIRST_COMPLETED)[0]: i = run.pop(f); r = f.result(); left.pop(i); yield i, r
        except BrokenProcessPool: alone = [i for i in [*run.values(), i] if i in left]
        finally: ex.shutdown(wait=False, cancel_futures=True)
        for i in dict.fromkeys(alone):
            with ProcessPoolExecutor(1) as one:
                try: r = one.submit(guarded, work, seconds, left[i]).result()
                except BrokenProcessPool: r = dict(not_assessed="the program crashed on this structure")
            left.pop(i); yield i, r
        alone = []


def compute(st: Store, stage, jobs, work, key, workers, seconds, sort=None) -> int:
    """Run a stage for every job whose stored result is missing or was made with other code or settings. Returns how many were run."""
    have = st.keys(stage); todo = [(i, a) for i, a in jobs if have.get(i) != key]
    if sort: todo.sort(key=lambda j: sort(j[0]))
    if not todo: return 0
    t0 = last = shown = time.time(); buf, n = [], 0; say(f"{stage}: {len(todo)} to do, {len(jobs) - len(todo)} kept")
    try:
        for i, r in spread(work, todo, workers, seconds):
            buf.append((i, key, r)); n += 1
            if time.time() - last > 5 or len(buf) >= 2000: st.put(stage, buf); buf, last = [], time.time()
            if time.time() - shown > 60: shown = time.time(); say(f"  {stage}: {n} of {len(todo)}, {(shown - t0) / n * (len(todo) - n) / 60:.0f} min left")
    finally: st.put(stage, buf)
    say(f"  {stage}: done in {(time.time() - t0) / 60:.1f} min"); return n
