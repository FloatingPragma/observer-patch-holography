"""Read the second mark directly and vary the grant on the four ambiguous pairs."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PAIRS = {
    (21, 38): ("01021101", "01021221"),
    (10, 3): ("01001121", "01121121"),
}


def witnesses():
    for pair, doors in PAIRS.items():
        for pr, code in product((False, True), doors):
            yield pr, pair, tuple(map(int, code)), 19 if pair[0] == 21 else 40, 2


def collect():
    c = run_path(str(HERE / "acquire.py"))
    panel, a = c["D"], c["A"]
    cache, rows = {}, []

    def measure(key, reporters=(38, 3), amount=5):
        pr = key[0]
        if (pr, reporters) not in cache:
            base = a["R"]["A"]["apparatus"](pr)
            reg, idx = a["R"]["SWAP"](base, *reporters)
            assert idx[reporters[0]] == 0 and idx[reporters[1]] == reg.bea
            assert all(reg.address(idx[u]) == base.address(u) for u in c["IDS"])
            cache[pr, reporters] = reg, {u: int(idx[u]) for u in c["IDS"]}
        args = (*cache[pr, reporters], *key[1:], 48, 0)
        row = c["run"](*args, False, reporters, amount)
        assert row == c["run"](*args, True, reporters, amount)
        rows.append([*key, reporters, amount, *row])

    for pr, pair, first, prep in product((False, True), panel["PAIRS"], (40, 19), (1, 2)):
        for hand in panel["openings"](pair):
            measure((pr, pair, hand, first, prep))
        print(len(rows), flush=True)
    for key in witnesses():
        for amount in (1, 2, 3, 4, 6):
            measure(key, (40, 19), amount)
    assert len(rows) == 1336
    raw = json.dumps(rows, separators=(",", ":")).encode()
    print(len(rows), len(raw), sha256(raw).hexdigest(), flush=True)
    path = HERE / "register.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    collect()
