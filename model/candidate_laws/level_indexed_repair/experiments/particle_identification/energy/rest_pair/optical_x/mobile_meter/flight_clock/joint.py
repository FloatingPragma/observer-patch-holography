"""Two local books and no marks. Keep the two clock powers separate."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "pages.py"))
A, T, U, Y, F, ROSTER = (P[k] for k in ("A", "T", "U", "Y", "F", "ROSTER"))


def run(parent, budget, turns, mode, flip, reverse):
    lab = F["arm"](parent, turns, 0, mode, budget)
    b = lab.b
    assert not b.mask.any() and not b.page.any()
    if flip:
        i = lab.ids[T]
        b.priority[i] = b.priority[i, ::-1].copy()
    old = b.credit + b.debit
    sink = int(b.stock[-1])
    A["settle"](lab, reverse)
    assert b.stock[-1] == sink and not b.mask.any() and not b.page.any()
    books = lab.pages(old)
    assert set(map(int, books)) <= ROSTER, set(map(int, books)) - ROSTER
    return books


def collect(width, sense):
    parent, ref = F["rig"](width, sense)
    trials = {}
    for extra in (0, 1):
        for last in (0, 1):
            lab, setup = P["guide"](parent, extra, last)
            rows = {}
            for budget in (24, 33):
                for turns in range(3):
                    for mode in ("plain", "vacant"):
                        for flip in (0, 1):
                            k = f"{budget}/{turns}/{mode}/{flip}"
                            rows[k] = run(lab, budget, turns, mode, flip, width == 9)
            trials[f"{extra}/{last}"] = dict(setup=setup, trials=rows)
    ref["panels"] = trials
    return ref


def main():
    data = {}
    for sense in (1, -1):
        for width in (9, 10):
            row = collect(width, sense)
            assert data.setdefault(str(sense), row) == row
            print(sense, width, flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "joint.json.gz"
    if sys.argv[1:] == ["--record"] and not file.exists():
        with file.open("xb") as writer:
            writer.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
