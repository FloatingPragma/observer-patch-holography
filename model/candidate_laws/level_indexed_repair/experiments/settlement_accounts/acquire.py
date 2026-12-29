"""Full ordinary settlements. Prefix sizes are external checkpoints for auditing only."""

from collections import Counter
from hashlib import sha256
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from engine import VERSION, Settlement, prepare

DIR = runpy.run_path(str(HERE / "accounts.py"))


def topology(level):
    a = prepare(level)
    degrees = Counter(sum(bool(a.active[v]) for v in a.near[h]) for h in np.flatnonzero(a.active))
    return dict(sorted(degrees.items()))


def opening(name, case):
    if name == "private":
        seed, stock, priority = case
        return prepare(0, seed=seed, stock=stock, reverse_priority=priority)
    if name == "cuts":
        a = prepare(int(case == "level1"), stock=1 if case == "last" else 4,
                    reverse_priority=(case == "reverse"))
        if case == "last":
            a.stock[33] = 2
            a.hand[33] = a.near[33].tolist().index(a.sink)
        if case == "vacancies":
            for h in np.flatnonzero(a.active):
                a.stock[h] = (h * 5 + 2) % 8
        return a
    seed, priority, d, mode = case
    a = prepare(0, seed=seed, stock=1, reverse_priority=priority)
    a.stock[3] = 1 + 3*d
    a.stock[5] = 19
    a.stock[6] = 1 if mode == "off" else 2
    for h, v in ((6, 3), (3, 0), (0, 3)):
        a.hand[h] = a.near[h].tolist().index(v)
    a.mask[a.sources[4]] = 0
    a.sources[4] = 6
    a.mask[6] = 0 if mode == "mute" else 16
    return a


def capture(name, case):
    from reference import run
    a = opening(name, case)
    bank = Settlement(a)
    sizes = []
    homes = [int(h) for h in np.flatnonzero(a.active)]
    if name == "cuts":
        prev = np.zeros_like(bank.credit)
        while not bank.settled:
            bank.advance(1)
            totals = bank.credit + bank.debit
            sizes.append(bytes((totals-prev)[homes].tolist()).hex())
            prev = totals
    else:
        bank.advance()
    assert VERSION == "level_indexed_repair/0.1" and bank.settled
    assert Settlement(a).advance(reverse=True).fingerprint() == bank.fingerprint()
    for field, value in run(a).items():
        assert np.array_equal(getattr(bank, field), value), field
    books = {str(h): [a.near[h].tolist(), a.priority[h].tolist(),
                      bank.words(h).tobytes().hex(), int(a.stock[h]), int(a.hand[h])]
             for h in homes}
    return [case, bank.fingerprint(), books, sizes]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--capture"]):
        raise SystemExit("Enable assertions. Use --capture only for a new archive.")
    for name, cases in (("cuts", DIR["CUTS"]), ("marks", DIR["TRIALS"]),
                        ("private", DIR["PRIVATE"])):
        data = [capture(name, case) for case in cases]
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / (name + ".json.gz")
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as file:
                file.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(name, len(cases), path.stat().st_size, sha256(raw).hexdigest(), flush=True)
    for level in (*range(6), 202):
        print(level, topology(level))
