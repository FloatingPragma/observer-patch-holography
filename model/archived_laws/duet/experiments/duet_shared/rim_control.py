"""An observer clock whose stop depends on the type of the last mark."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys

from scipy.stats import binomtest

from . import flight, fork_clock

MANIFEST = "964bc076d5103519731d503e4d647473b5097847ebc6d14b4364158a13d14123"
KINDS = ("load", "face", "reserve")


def local(rows):
    return [
        row[0]
        for row in rows
        for kind, home, bit, _ in row[6]
        if kind == "readiness" and home == 6 and bit == "ready"
    ]


def check(root):
    folder = root / "native"
    manifest = folder / "manifest.json"
    if sha256(manifest.read_bytes()).hexdigest() != MANIFEST:
        raise ValueError("Wrong default-hand releases")
    records = json.loads(manifest.read_bytes())["runs"]
    pages = {name: [] for name in flight.LAWS}
    for r in records:
        rows = fork_clock.packet(folder, r)
        pages[r["law"]].append(local(rows[r["booked"] :]))
    result = {}
    for name, panel in pages.items():
        assert len(panel) == 5120 and all(m and m[-1] != "reserve" for m in panel)
        initial = Counter(m[0] for m in panel)
        totals = Counter(t for m in panel for t in m)
        singles = sum(len(m) == 1 for m in panel)
        tests = [
            float(binomtest(initial[k], len(panel), n / 55).pvalue)
            for k, n in zip(KINDS, (26, 25, 4), strict=True)
        ]
        result[name] = dict(
            first=[initial[k] for k in KINDS],
            all_marks=[totals[k] for k in KINDS],
            tests=tests,
            single=singles,
            no_reserve_under_thinning=(51 / 55) ** singles,
        )
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    print(json.dumps(check(Path(sys.argv[1])), indent=2))
