"""Capture balanced periods, a shortened return control and a prospective warning."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
PLAN = json.loads((HERE / "PREREG.json").read_bytes())
SKY = LAW / "experiments/tidal_shape/registration/sky"
KEYS = [(pr, 0, 0, 1, 113, 118) for pr in (False, True)]


def capture():
    for name, digest in PLAN["sha256"].items():
        assert sha256((LAW / name).read_bytes()).hexdigest() == digest, name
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
        ends = [int(idx[u]) for u in (19, 40)]
        assert ends == [bank.a.bea, 0]

        def credits(b):
            return [int(b.credit[i]) for i in ends]

        def exchange(a, x, b, y):
            batch = [int(idx[a])] * x + [int(idx[b])] * y
            trial = reserve(bank, batch)
            start = positions(trial)
            lo = credits(trial)
            advance_reserved(trial, batch, reverse=reverse)
            assert trial.settled and not trial.remaining
            hi = credits(trial)
            marks = [
                trial.front[1 - i, left:right].tolist()
                for i, (left, right) in enumerate(zip(lo, hi, strict=True))
            ]
            return [[a, x, b, y], new(trial, start), marks]

        opening = [
            credits(bank),
            bank.known[loc, ::-1].tolist(),
            bank.hand[loc].tolist(),
            int(bank.progress[0]) % 2,
            [int(u) % 2 for u in loc],
        ]
        records = (
            [opening]
            + [
                exchange(a, n, b, n)
                for a in (3, 21)
                for b in (10, 38)
                for n in (20, 40, 60, 80)
            ]
            + [
                exchange(21, 216, 38, 207),
                exchange(3, 347, 10, 300),
                exchange(3, 347, 10, 340),
                exchange(3, 346, 10, 300),
            ]
        )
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
    target = HERE / "warning.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
