"""Price two actual purchases on disposable copies of each free, settled source cut."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "programs.py"))
native = run_path(str(HERE.parents[2] / "acquire.py"))
PROBE, BUYER, X, FAR = (lab[k] for k in ("PROBE", "BUYER", "X", "FAR"))


def quote(bank, pay, site):
    trials = []
    for amount in (1, 2):
        _, words = pay(bank, {site: amount}, limit=2)
        trials.append(words)
        if any(v < 3 for v in bytes.fromhex(words.get(site, ""))):
            return trials
    raise ValueError("A settled register failed its two-grant bid")


def probes(bank, pay):
    _, dark = pay(bank, {})
    _, bright = pay(bank, {PROBE: 12})
    nearby, single = pay(bank, {X: 1})
    return {
        "dark": dark,
        "bright": bright,
        "single": single,
        "buyer": quote(bank, pay, BUYER),
        "probe": quote(bank, pay, PROBE),
        "far_before": quote(bank, pay, FAR),
        "far_after": quote(nearby, pay, FAR),
    }


def acquire(width):
    data = native["acquire"](width, lab["programs"], inquiry=probes, tail=100)
    return {name: row["rows"] for name, row in data.items()}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    data = acquire(2)
    assert data == acquire(3)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        len(data) * len(lab["programs"]),
        "source cuts with two probes repeated on both collars.",
    )
