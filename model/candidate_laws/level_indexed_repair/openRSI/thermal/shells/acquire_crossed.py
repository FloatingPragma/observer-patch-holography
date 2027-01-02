"""Acquire the crossed count panel. See CROSSED_PLAN.md."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]

KEYS = [(rev, 0, 0, 0, 113, 118) for rev in (False, True)]
SITES = (3, 10, 8, 23)
PARTIAL = (23, 1017, 0, 0)


def menu():
    # On a complete return the turns at 3 and 10 sum to n.
    for L in range(3, 625, 3):
        for R in range(3, 625 - L, 3):
            if (3 * L + R) % 8:
                continue
            u, v = (3 * L + R) // 8, (L + 3 * R) // 8
            n = 1040 - 7 * (L + R) // 6
            lo = max((L + n + 3) // 4, n - (8 * R // 3 - v))
            hi = min((3 * n - R) // 4, 8 * L // 3 - u)
            if lo > hi:
                continue
            s = (lo + hi) // 2
            t = n - s
            g = (3 * s - t - L, 3 * t - s - R, 8 * L // 3 - u - s, 8 * R // 3 - v - t)
            assert min(g) >= 0 and sum(g) == 1040
            yield g
    yield (0, 0, 78, 442)
    # Two later tests for a constant calibration on the original interior.
    yield (0, 0, 442, 78)
    yield (0, 0, 848, 432)


def capture():
    base = run_path(str(HERE / "acquire_fronts.py"))
    SKY = base["SKY"]
    PLAN = base["PLAN"]
    for name, digest in PLAN["sha256"].items():
        assert sha256((LAW / name).read_bytes()).hexdigest() == digest, name
    lib = run_path(str(SKY / "drives.py"))
    panel = lib["PANEL"]
    rows = panel["records"]()
    initial = json.loads(decompress((SKY / "drives.json.gz").read_bytes()))
    saved = {tuple(r[:6]): (r, q[0]) for r, q in zip(rows, initial, strict=True)}
    results, carried = {}, {}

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

        records, readings = [], []
        start, lo = positions(bank), credits(bank)
        for grant in (*menu(), PARTIAL):
            batch = {int(idx[u]): n for u, n in zip(SITES, grant, strict=True) if n}
            b = reserve(bank, batch)
            advance_reserved(b, batch, reverse=reverse)
            assert b.settled and not b.remaining
            assert all(b.stock[u] == 1 for u in loc)
            assert all(b.hand[u] == bank.hand[u] for u in loc) == (grant != PARTIAL)
            marks = [
                b.front[1 - i, lo[i] : int(b.credit[u])].tolist()
                for i, u in enumerate(ends)
            ]
            records.append([grant, new(b, start), marks])
            # Follow-up. Local reports at all eight stations, same cut as the original books.
            readings.append(b.known[loc, ::-1].tolist())
        print(key, reverse, len(records), flush=True)
        if reverse:
            assert results[key] == [lo, records]
            assert carried[key] == readings
        else:
            results[key] = [lo, records]
            carried[key] = readings

    for row in lib["T"]["acquire"](
        jobs=KEYS, orders=panel["orders"], stop_at=panel["stop"], after=inspect
    ):
        assert row == saved[tuple(row[:6])][0]
    return (
        [[key, results[key][0], results[key][1][:-3]] for key in KEYS],
        [carried[key][:-3] for key in KEYS],
        [[results[key][1][-3:-1], carried[key][-3:-1]] for key in KEYS],
        [[results[key][1][-1], carried[key][-1]] for key in KEYS],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--partial"]):
        raise SystemExit("Enable assertions. Recording creates only absent archives.")
    names = ("crossed", "crossed_reports", "crossed_extra", "crossed_partial")
    for name, data in zip(names, capture(), strict=True):
        raw = json.dumps(data, separators=(",", ":")).encode()
        print(name, len(raw), sha256(raw).hexdigest(), flush=True)
        path = HERE / (name + ".json.gz")
        if sys.argv[1:] == ["--record"] or (
            sys.argv[1:] == ["--partial"] and name == "crossed_partial"
        ):
            with path.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
