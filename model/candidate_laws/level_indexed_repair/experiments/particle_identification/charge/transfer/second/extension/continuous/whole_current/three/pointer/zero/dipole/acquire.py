"""Take three fresh surveys on separate copies of each settled preparation."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
study = run_path(str(HERE / "program.py"))
base = run_path(str(HERE.parents[2] / "acquire.py"))


def inquire(after, pay):
    region = study["panel"]
    answers = []
    for lane in (0, 1):
        donors = {u: 1 for u in region if u % 2 == lane}
        _, books = pay(after, donors, limit=2)
        answers.append(books)
    _, doors = pay(after, dict.fromkeys(region, 2), limit=2)
    return [*answers, doors]


def acquire(width):
    runs = base["acquire"](width, study["menus"](), inquiry=inquire, tail=100)
    return {mode: run["rows"] for mode, run in runs.items()}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates the archive.")
    runs = acquire(2)
    assert runs == acquire(3)
    raw = json.dumps(runs, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both collars agreed on 100 preparations and the three fresh surveys.")
