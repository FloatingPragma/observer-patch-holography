"""Measure complete cycles after the first clearance in four fixed 1486 books."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
SKY = LAW / "experiments/tidal_shape/registration/sky"
KEYS = [(pr, 0, 0, c, 113, 118) for pr in (False, True) for c in (0, 1)]


def capture():
    lib = run_path(str(SKY / "drives.py"))
    panel = lib["PANEL"]
    rows = panel["records"]()
    initial = json.loads(decompress((SKY / "drives.json.gz").read_bytes()))
    saved = {tuple(r[:6]): (r, q[0]) for r, q in zip(rows, initial, strict=True)}
    results = {}

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        loc = [int(idx[i]) for i in lib["T"]["U"]]

        def positions(b):
            return [int(b.credit[i] + b.debit[i]) for i in loc]

        def new(b, cuts):
            return [
                b.words(u)[k:].tobytes().hex() for u, k in zip(loc, cuts, strict=True)
            ]

        cuts = positions(bank)
        bank.advance(reverse=reverse)
        assert bank.settled and new(bank, cuts) == saved[key][1]
        assert all(bank.stock[u] == 1 for u in loc)
        records = []
        for sites, n in [([10], 1040), ([10, 3], 20)]:
            child = reserve(bank, {int(idx[u]): 2 * n for u in sites})
            grants = [int(idx[u]) for u in sites]
            path = []
            for j in range(2 * n):
                cuts = positions(child)
                advance_reserved(child, grants, reverse=reverse)
                assert child.settled and all(child.stock[u] == 1 for u in loc)
                for site in grants:
                    assert child.funding_log[site, cuts[loc.index(site)]] == (1,)
                path.append(new(child, cuts))
                if (j + 1) % n == 0:
                    assert all(bank.hand[i] == child.hand[i] for i in loc)
            assert not child.remaining
            records.append(path)
        if reverse:
            assert records == results[key]
        else:
            results[key] = records
            print(key, "captured", flush=True)

    for row in lib["T"]["acquire"](
        jobs=KEYS, orders=panel["orders"], stop_at=panel["stop"], after=inspect
    ):
        assert row == saved[tuple(row[:6])][0]
    return [[key, *results[key]] for key in KEYS]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    target = HERE / "cycles.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
