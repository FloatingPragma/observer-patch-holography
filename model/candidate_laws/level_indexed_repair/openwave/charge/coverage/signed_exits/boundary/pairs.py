"""All unassisted two-source comparisons on the bounded postflight."""

import gzip
import json
import sys
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
chart = A["chart"]


def acquire():
    base = A["field_and_flight"]()
    assert base.fingerprint() == chart["baseline"]["parent"]["postflight"]
    start = A["mark"](base)

    def trial(inputs, reverse):
        bank = A["reserve"](base, inputs)
        A["admit"](bank, inputs, reverse=reverse)
        assert bank.settled
        return A["tapes"](bank, start)

    sources = [f[0] for f in chart["menu"] if len(f) == 1]
    a, b = chart["initial"]
    menu = [{s: 1} for s in sources] + [
        {u: 1, v: 1} for u, v in combinations(sources, 2)
    ]
    for n in (3, 9, 27, 81):
        menu.extend([{a: n}, {b: n}, {a: n, b: n}])
    return [[inputs, trial(inputs, False), trial(inputs, True)] for inputs in menu]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "pairs.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("148 pairs of independent native clearances reproduced.")
