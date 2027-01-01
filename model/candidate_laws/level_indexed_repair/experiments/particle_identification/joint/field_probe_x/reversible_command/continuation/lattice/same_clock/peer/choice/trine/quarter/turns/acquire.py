"""Finish all writing. Order pairs of local calls, then make the detector choice."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "acquire.py"))
T, Q, A = P["L"]["T"], P["Q"], P["A"]


def program(v, orientation, fast):
    a, b, c = Q["bits"](v)
    ab = (b ^ c, a ^ c)
    groups = ((ab + ab[::-1]) * 2, (a ^ b, 0) * 4, (a ^ b, a ^ b) * 4)[fast]
    out = []
    for j, d in enumerate((a, b, c) + groups):
        z = (orientation >> j) & 1
        out.append((z, z ^ d, z ^ d))
    return out


def detector(setting):
    if setting == 8:  # Unencoded question
        return (0, 0, 1) + (0,) * 8
    i, j, k = Q["bits"](setting)
    return (i, j, k) + (i ^ j, k) * 4


def acquire(width, sense):
    a, ids, cells, chart = T["layout"](width, sense, count=11, drain=True)
    base = A["Settlement"](a).advance()
    assert base.settled and not base.credit.any()
    allowed = {ids[u] for c in cells for u in c.values()}
    assert len(allowed) == 176

    def capture(bank):
        assert bank.settled and bank.stock[-1] == 88
        assert bank.stock[:-1].max() == 1 and not bank.page.any()
        assert set(np.flatnonzero(bank.credit + bank.debit)) <= allowed
        return [
            [bank.words(ids[u]).tobytes().hex() for u in sorted(c.values())]
            for c in cells
        ]

    def prepare(config):
        b = P["prepare"](base, ids, cells, config, 0)
        assert all(b.credit[ids[c[side]]] == 0 for c in cells for side in "xy")
        assert not b.known.any()
        return b

    def ask(bank, indices, sides):
        return P["release"](bank, ids, [cells[j] for j in indices], sides, sense)

    # A fixed four-way calibration for each cell. Both detector choices
    # tested with and without an earlier U payment.
    library = {}
    for z, split in product(range(2), repeat=2):
        b = prepare([(z, z ^ split, z ^ split)] * 11)
        for early in range(2):
            start = ask(b, range(11), [0] * 11) if early else b
            for side in range(2):
                shot = ask(start, range(11), [side] * 11)
                library[f"{z}{split}{early}{side}"] = capture(shot)

    # Independent intact chains. No private feedback between the calls.
    runs = {}
    for fast, v in product(range(3), range(8)):
        signs = (73 + 227 * v + 967 * min(fast, 1)) % 2048
        b = prepare(program(v, signs, fast))
        for order in ("0123", "1032", "02"):
            now = b
            history = {}
            for t in range(1 + len(order)):
                if t:
                    lo = 3 + 2 * int(order[t - 1])
                    now = ask(now, (lo, lo + 1), (0, 0))
                settings = (0, 4, 8) if order == "0123" else (1, 7)
                history[str(t)] = {
                    "prefix": capture(now),
                    "questions": {
                        str(s): capture(ask(now, range(11), detector(s)))
                        for s in settings
                    },
                }
            runs[f"{fast}{v}{order}"] = dict(signs=signs, history=history)
    print(width, sense, len(runs), "chains", flush=True)
    return dict(
        mount=[width, sense], cells=cells, chart=chart, library=library, runs=runs
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates a missing file.")
    rows = [acquire(*m) for m in A["MOUNTS"]]
    later = []
    for lab in rows:
        runs = lab["runs"]
        later.append(
            {key: runs.pop(key) for key in sorted(runs) if key.startswith("2")}
        )
    original = json.dumps(rows, separators=(",", ":"), sort_keys=True).encode()
    assert decompress((HERE / "books.json.gz").read_bytes()) == original
    raw = json.dumps(later, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "second.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
