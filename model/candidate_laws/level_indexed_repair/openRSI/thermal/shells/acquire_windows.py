"""Read clearances on one continued copy per grouping and initial opening."""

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
KEYS = [(pr, 0, 0, c, 113, 118) for pr in (False, True) for c in (0, 1)]


def capture(fixed):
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
        pool = []
        paths = []
        amounts = {
            "A": {int(idx[3]): 52, int(idx[10]): 468},
            "B": {int(idx[3]): 468, int(idx[10]): 52},
        }
        if fixed:
            amounts = {
                "P": {int(idx[3]): 156, int(idx[10]): 364},
                "Q": {int(idx[3]): 316, int(idx[21]): 48, int(idx[10]): 156},
            }
        for period in ("PPQQ",) if fixed else ("AABB", "ABAB"):
            # Reserve in advance. Admit each purchase only at its own cut.
            sequence = period * (201 if fixed else 41)
            totals = {}
            for letter in sequence:
                for i, n in amounts[letter].items():
                    totals[i] = totals.get(i, 0) + n
            t = reserve(bank, totals)
            route = []
            for letter in sequence:
                start = positions(t)
                advance_reserved(t, amounts[letter], reverse=reverse)
                assert t.settled and all(t.stock[u] == 1 for u in loc)
                reading = [new(t, start), [int(t.hand[i]) for i in loc]]
                if reading not in pool:
                    pool.append(reading)
                route.append(pool.index(reading))
            assert not t.remaining
            paths.append(route)
        records = [pool, paths]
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
    fixed = sys.argv[1:2] == ["--fixed"]
    extra = sys.argv[2:] if fixed else sys.argv[1:]
    if not __debug__ or extra not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    raw = json.dumps(capture(fixed), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    target = HERE / ("fixed.json.gz" if fixed else "windows.json.gz")
    if extra:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
