"""Send both units through independent delay settings to one reporter."""

import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[5]))
from engine import VERSION, Settlement, prepare
from reference import run


def capture(levels, seed, reverse, silent):
    a = prepare(level=0, stock=1, seed=seed, reverse_priority=reverse)
    assert a.bea == 11 and VERSION == "level_indexed_repair/0.1"
    a.stock[10] += 2
    if silent:
        a.mask[:] = 0

    def aim(x, y):
        a.hand[x] = a.near[x].tolist().index(y)

    aim(10, 1)
    assert a.near[10, (a.hand[10]+1) % 3] == 15
    aim(11, 0)
    aim(13, 14)
    aim(14, 11)
    aim(28, 31)
    aim(18, 11)
    for (x, y, z, onward), n in zip(
            [(1, 4, 9, 2), (2, 7, 20, 13), (15, 12, 23, 28), (31, 36, 27, 18)],
            levels, strict=True):
        aim(x, y if n else onward)
        aim(y, z if n == 2 else x)
        aim(z, y)
        assert a.near[x, (a.hand[x] + int(n > 0)) % 3] == onward
        assert a.near[y, (a.hand[y] + int(n == 2)) % 3] == x
    bank = Settlement(a).advance()
    control = Settlement(a).advance(reverse=True)
    assert bank.settled and control.settled and bank.fingerprint() == control.fingerprint()
    for name, value in run(a).items():
        assert np.array_equal(value, getattr(bank, name)), name
    books = {str(h): bank.words(h).tobytes().hex() for h in range(a.sink) if a.active[h]}
    return bank.fingerprint(), books, bank.front[0, :bank.credit[0]].tolist()


def acquire():
    data = []
    for seed, rev in ((1477, False), (1477, True), (31091, False)):
        a = prepare(level=0, stock=1, seed=seed, reverse_priority=rev)
        wiring = {str(h): [a.near[h].tolist(), a.priority[h].tolist()]
                  for h in range(a.sink) if a.active[h]}
        rows = [[setting, silent, *capture(setting, seed, rev, silent)]
                for setting, silent in product(product(range(3), repeat=4), (False, True))]
        data.append([seed, rev, wiring, rows])
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--capture"]):
        raise SystemExit("Enable assertions. Use --capture only for a new archive.")
    data = acquire()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "series.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(len(data), sha256(raw).hexdigest(), file.stat().st_size)
