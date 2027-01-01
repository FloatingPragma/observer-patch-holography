"""Fresh native drives. Fund each sequence without consulting any middle report."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parents[2] / "acquire.py"))
RIG = BASE["RIG"]
OUT = HERE / "books.json.gz"


def program(d, e):
    def block(x):
        return x + "N" * 6

    first = block(d) + 2 * block(e) + "N" * 7
    last = block(d) + 2 * block("N") + "N" + "W" * 6
    settings = {"original": first + last}
    for j in range(1, 5):
        shifted = "N" + d + e + "N" * (24 - j) + e + "N" * j
        assert sorted(shifted) == sorted(first)
        settings[str(j)] = shifted + last
        if j == 1:
            settings["probe"] = shifted + "N" * 6 + last
    for label, grants in settings.items():
        yield label, "W" + grants + "N" * 6


def release(base, chart, sequence):
    """Start a fresh clone of the commissioned preparation for each arm."""
    scope = list(map(int, chart))
    lab = RIG["LAB"]
    b = lab["clone"](base.b, base.ids, space=256, roster=scope)
    b.front = np.pad(b.front, ((0, 0), (0, 256)))
    assert not b.mask.any()
    trial = lab["Lab"](b, base.ids)
    offsets = {
        str(u): [int(a[base.ids[u]]) for a in (b.debit, b.credit)] for u in scope
    }
    tickets = []
    for c in sequence:
        u = BASE["ID"][c]
        trial.funds(u, 1)
        while u in RIG["CREW"]:
            i = trial.ids[u]
            assert b.stock[i] == 2
            trial.command([i])
            tickets.append(trial.ticket(u))
            u = tickets[-1][1]
        assert u in RIG["OUT"]
    words = {
        str(u): b.words(trial.ids[u])[sum(offsets[str(u)]) :].tobytes().hex()
        for u in scope
    }
    return dict(
        offsets=offsets, tickets=tickets, words=words, end=RIG["snapshot"](trial)
    )


def acquire():
    prior = BASE["TEST"]["LAB"]["read"]("books.json.gz")
    records = {}
    for width, sense in ((5, 1), (6, -1)):
        key = f"{width}/{sense}"
        records[key] = {}
        flight, (cut,) = RIG["FORK"]["catch"](
            width, sense, BASE["P"], True, stop_numbers=(7,)
        )
        base, setup = RIG["commissioned"](cut, BASE["N"])
        assert json.loads(json.dumps(flight)) == prior[key]["flight"]
        assert json.loads(json.dumps(setup)) == prior[key]["preparation"]
        for d, e in ("PZ", "ZP"):
            for setting, sequence in program(d, e):
                trial = release(base, prior[key]["chart"], sequence)
                records[key].setdefault(setting, {})[d] = trial
                print(key, setting, d, len(trial["tickets"]), flush=True)
    return json.dumps(records, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    raw = acquire()
    if sys.argv[1:]:
        with OUT.open("xb") as f:
            f.write(compress(raw, compresslevel=9, mtime=0))
    assert raw == decompress(OUT.read_bytes())
    print(sha256(raw).hexdigest())
