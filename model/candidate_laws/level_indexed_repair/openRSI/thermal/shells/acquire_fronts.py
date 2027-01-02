"""Read both registered receipt histories across repeated clearances."""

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


def capture(panel_name="fronts"):
    keys = [k for k in KEYS if panel_name == "fronts" or k[3] == 1]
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

        def exchange(a, x, b, y, laps):
            batch = [int(idx[a])] * x + [int(idx[b])] * y
            trial = reserve(bank, batch * laps)
            record = [[a, x, b, y], credits(trial)]
            for _ in range(laps):
                start = positions(trial)
                lo = credits(trial)
                advance_reserved(trial, batch, reverse=reverse)
                assert trial.settled and all(trial.stock[u] == 1 for u in loc)
                hi = credits(trial)
                marks = [
                    trial.front[1 - i, left:right].tolist()
                    for i, (left, right) in enumerate(zip(lo, hi, strict=True))
                ]
                record.append([new(trial, start), marks])
            assert not trial.remaining
            return record

        if panel_name in ("both", "two"):
            n = 3120 if panel_name == "both" else 1820
            records = [exchange(a, n, b, n, 1) for a in (3, 21) for b in (10, 38)]
            if panel_name == "two":
                records.append(exchange(3, n, 10, 780, 1))
        elif panel_name in ("drift", "three"):
            sizes = (
                ((40, 120), (80, 240), (160, 480), (40, 40))
                if panel_name == "drift"
                else ((120, 360), (120, 240), (80, 160), (40, 240))
            )
            records = [exchange(a, x, 10, y, 1) for x, y in sizes for a in (3, 21)]
        else:
            records = [exchange(3, x, 10, 1040 - x, 3) for x in range(0, 1041, 104)]
            if key[3] == 1:
                records.extend(exchange(21, 936, b, 104, 1) for b in (10, 38))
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
    name = "fronts"
    if args and args[0] in ("--both", "--two", "--drift", "--three"):
        name = args.pop(0)[2:]
    if not __debug__ or args not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    raw = json.dumps(capture(name), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    target = HERE / (name + ".json.gz")
    if args:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
