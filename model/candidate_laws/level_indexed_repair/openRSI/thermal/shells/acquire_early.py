"""Read the first marks at 8, or two cleared purchases with no reset."""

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


def capture(mode="early"):
    keys = [(pr, 0, 0, 0, 113, 118) for pr in (False, True)]
    old = {tuple(k): rows for k, *rows in run_path(str(HERE / "fronts.py"))["read"]()}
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

        u = int(idx[8])
        assert loc[1] == u
        assert credits(bank) == [121, 122]
        start = positions(bank)

        def closing(b):
            assert b.settled and not b.remaining and all(b.stock[v] == 1 for v in loc)
            return [
                new(b, start),
                [
                    b.front[1 - i, lo:hi].tolist()
                    for i, (lo, hi) in enumerate(
                        zip(credits(bank), credits(b), strict=True)
                    )
                ],
            ]

        def exchange(x):
            grants = {int(idx[3]): x, int(idx[10]): 1040 - x}
            trial = reserve(bank, grants)
            before = int(trial.credit[u])
            opening = [before, int(trial.known[u, 0])]
            advance_reserved(trial, grants, limit=0, reverse=reverse)
            marks = []
            for _ in range(60):
                advance_reserved(trial, limit=1, reverse=reverse)
                receipts = int(trial.credit[u]) - before
                if receipts == len(marks):
                    continue
                assert receipts == len(marks) + 1
                marks.append([positions(trial)[1] - start[1], int(trial.known[u, 0])])
                if receipts == 4:
                    break
            assert len(marks) == 4
            position, fourth = marks.pop()
            advance_reserved(trial, reverse=reverse)
            closed = closing(trial)
            # Additional check after the forecast. The next issue to 19
            # should deliver this same value at the second receipt there.
            assert position == 7 and fourth == closed[1][0][1], (
                key,
                x,
                position,
                fourth,
            )
            plain = reserve(bank, grants)
            advance_reserved(plain, grants, reverse=reverse)
            assert closing(plain) == closed
            if x % 104 == 0:
                row = old[key][x // 104]
                assert row[:3] == [[3, x, 10, 1040 - x], credits(bank), closed]
            return [x, credits(bank), opening, marks, closed]

        def pair(x, y, total=1040):
            a, b = int(idx[3]), int(idx[10])
            trial = reserve(bank, {a: x + y, b: 1040 + total - x - y})
            record = [x, y] if total == 1040 else [x, y, total]
            for t, n in ((x, 1040), (y, total)):
                base = positions(trial)
                lo = credits(trial)
                advance_reserved(trial, {a: t, b: n - t}, reverse=reverse)
                assert trial.settled and all(trial.stock[v] == 1 for v in loc)
                marks = [
                    trial.front[1 - i, left:right].tolist()
                    for i, (left, right) in enumerate(
                        zip(lo, credits(trial), strict=True)
                    )
                ]
                record.append(
                    [new(trial, base), marks, [int(trial.hand[v]) for v in loc]]
                )
            assert not trial.remaining
            return record

        if mode == "hidden":
            records = [
                pair(x, y, total)
                for x in (520, 521)
                for y, total in ((1, 1), (0, 1), (3, 3))
            ]
        elif mode == "cancel":
            records = [
                pair(*order)
                for total in (104, 106)
                for x in range(8)
                for order in ((x, total - x), (total - x, x))
            ]
        else:
            records = [
                exchange(x) for x in sorted(set(range(8)) | set(range(0, 1041, 104)))
            ]
        if reverse:
            assert records == results[key]
        else:
            results[key] = records
            print(key, "captured", flush=True)

    for row in lib["T"]["acquire"](
        jobs=keys, orders=panel["orders"], stop_at=panel["stop"], after=inspect
    ):
        assert row == saved[tuple(row[:6])][0]
    return [[key, *results[key]] for key in keys]


if __name__ == "__main__":
    args = sys.argv[1:]
    mode = args.pop(0)[2:] if args and args[0] in ("--cancel", "--hidden") else "early"
    if not __debug__ or args not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    raw = json.dumps(capture(mode), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    target = HERE / (mode + ".json.gz")
    if args:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
