import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


def latest(path):
    """A record or a table of the newest run of the original pipeline. results/ and report/ keep the run of 28 December, the baseline of the screen command; rerun/ holds the run made after the last corrections."""
    new = f"rerun/{path.removeprefix('report/')}"; return new if (ROOT / new).exists() else path
