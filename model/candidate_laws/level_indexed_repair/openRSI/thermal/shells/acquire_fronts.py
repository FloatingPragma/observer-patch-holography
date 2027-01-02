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
    command = (
        0
        if panel_name
        in (
            "reserve",
            "phase",
            "cycles",
            "two_cuts",
            "tangent",
            "wide",
            "seven",
            "six_cuts",
            "news",
        )
        else 1
    )
    keys = [k for k in KEYS if panel_name == "fronts" or k[3] == command]
    for name, digest in PLAN["sha256"].items():
        assert sha256((LAW / name).read_bytes()).hexdigest() == digest, name
    lib = run_path(str(SKY / "drives.py"))
    panel = lib["PANEL"]
    rows = panel["records"]()
    initial = json.loads(decompress((SKY / "drives.json.gz").read_bytes()))
    saved = {tuple(r[:6]): (r, q[0]) for r, q in zip(rows, initial, strict=True)}
    slots = run_path(str(HERE / "warning.py"))["SLOTS"]
    results = {}

    if panel_name == "news":
        data = decompress((HERE / "seven.json.gz").read_bytes())
        assert (
            sha256(data).hexdigest()
            == "31b0d14ed05cb0bab051b933bf201244edfa2ca9f176263858deb1c32b4781ca"
        )
        archive = json.loads(data)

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

        def segment(trial, start, lo):
            hi = credits(trial)
            assert trial.settled and all(trial.stock[u] == 1 for u in loc)
            marks = [
                trial.front[1 - i, left:right].tolist()
                for i, (left, right) in enumerate(zip(lo, hi, strict=True))
            ]
            return [new(trial, start), marks]

        def send(trial, paid):
            payer = int(idx[10])
            triggers = {144 * 104: (23, 31), 147 * 104: (25, 31), 150 * 104: (25, 30)}
            signal = reserve(trial, {payer: 23})
            lo, start = credits(signal), positions(signal)
            base = int(signal.debit[payer])
            dates = []
            advance_reserved(signal, {payer: 18}, limit=0, reverse=reverse)
            for target, amount in zip(triggers[paid], (4, 1), strict=True):
                for _ in range(100):
                    if int(signal.debit[payer]) - base >= target:
                        break
                    advance_reserved(signal, limit=1, reverse=reverse)
                assert int(signal.debit[payer]) - base == target
                dates.append(
                    positions(signal)[loc.index(payer)] - start[loc.index(payer)]
                )
                advance_reserved(signal, {payer: amount}, limit=0, reverse=reverse)
            advance_reserved(signal, reverse=reverse)
            assert not signal.remaining
            return [dates, *segment(signal, start, lo)]

        traces = []

        def six_cuts(g):
            sites = (3, 10, 8, 21, 38, 23)
            batch = {int(idx[u]): b for u, b in zip(sites, g, strict=True) if b}
            trial = reserve(bank, {u: 6 * b for u, b in batch.items()})
            record = [list(g), credits(trial)]
            u = int(idx[3])
            for lap in range(6):
                start, lo = positions(trial), credits(trial)
                prefix = []
                if not lap:
                    base = int(trial.credit[u])
                    advance_reserved(trial, batch, limit=0, reverse=reverse)
                    for _ in range(40):
                        advance_reserved(trial, limit=1, reverse=reverse)
                        now = int(trial.credit[u]) - base
                        if now > (prefix[-1][0] if prefix else 0):
                            prefix.append(
                                [
                                    now,
                                    int(trial.debit[u])
                                    + int(trial.credit[u])
                                    - start[loc.index(u)],
                                    *trial.known[u, ::-1].tolist(),
                                ]
                            )
                    advance_reserved(trial, reverse=reverse)
                else:
                    advance_reserved(trial, batch, reverse=reverse)
                for v, b in batch.items():
                    assert trial.funding_log[v, start[loc.index(v)]] == (b,)
                record.append(
                    [*segment(trial, start, lo), trial.known[u, ::-1].tolist(), prefix]
                )
            assert not trial.remaining
            return record

        def seven(g):
            sites = (3, 10, 8, 21, 38, 23)
            batch = {int(idx[u]): b for u, b in zip(sites, g, strict=True) if b}
            trial = reserve(bank, {u: 104 * b for u, b in batch.items()})
            record = [list(g), credits(trial)]
            paid = 0
            trace = []
            for lap in range(104):
                start, lo = positions(trial), credits(trial)
                if panel_name == "news" and not lap:
                    u = int(idx[3])
                    base = int(trial.credit[u])
                    advance_reserved(trial, batch, limit=0, reverse=reverse)
                    for j in range(28):
                        advance_reserved(trial, limit=1, reverse=reverse)
                        now = int(trial.credit[u]) - base
                        if now > (trace[-1][0] if trace else 0):
                            trace.append(
                                [
                                    now,
                                    int(trial.debit[u])
                                    + int(trial.credit[u])
                                    - start[loc.index(u)],
                                    *trial.known[u, ::-1].tolist(),
                                ]
                            )
                    assert trace[-1][0] == 28
                    advance_reserved(trial, reverse=reverse)
                else:
                    advance_reserved(trial, batch, reverse=reverse)
                for u, b in batch.items():
                    assert trial.funding_log[u, start[loc.index(u)]] == (b,)
                part = segment(trial, start, lo)
                record.append(part)
                paid += bytes.fromhex(part[0][loc.index(int(idx[10]))]).count(
                    3 + slots[key[0], 10].index(23)
                )
            assert not trial.remaining
            answer = send(trial, paid)
            if panel_name == "news":
                assert [record, answer] == archive[int(key[0])][len(traces) + 1]
                traces.append(trace)
                return trace
            return record, answer

        def delayed(x, held, payment):
            donor, other = int(idx[3]), int(idx[10])
            trial = reserve(bank, {donor: x, other: 1040 - x})
            start = positions(trial)
            initial = credits(trial)
            debit = int(trial.debit[donor])
            advance_reserved(
                trial, {donor: x - held, other: 1040 - x}, limit=0, reverse=reverse
            )
            for _ in range(20000):
                if int(trial.debit[donor]) - debit >= 3 * payment - 1:
                    break
                advance_reserved(trial, limit=1, reverse=reverse)
            else:
                raise RuntimeError("Donor did not reach the registered issue")
            prefix = [n - m for n, m in zip(positions(trial), start, strict=True)]
            advance_reserved(trial, {donor: held}, reverse=reverse)
            assert trial.settled and not trial.remaining
            assert all(trial.stock[u] == 1 for u in loc)
            marks = [
                trial.front[1 - i, a:b].tolist()
                for i, (a, b) in enumerate(zip(initial, credits(trial), strict=True))
            ]
            return [[x, held, payment], initial, prefix, new(trial, start), marks]

        if panel_name == "reserve":
            records = [delayed(x, d, 220) for x in (312, 728) for d in (0, 8, 9)]
            records.extend(
                delayed(x, d, k)
                for x in (416, 624)
                for d, k in ((0, 290), (9, 220), (9, 290))
            )
        elif panel_name == "phase":
            records = [
                delayed(x, d, k)
                for a, k, holds in (
                    (104, 80, (0, 9, 10)),
                    (208, 150, (0, 13, 14)),
                    (416, 290, (10,)),
                )
                for x in (a, 1040 - a)
                for d in holds
            ]
        elif panel_name == "cycles":
            records = [exchange(3, x, 10, 1040 - x, 104) for x in (2, 3, 4, 317, 723)]
        elif panel_name == "six_cuts":
            records = [
                six_cuts(g)
                for g in (
                    (520, 400, 97, 0, 0, 23),
                    (520, 403, 95, 6, 1, 15),
                    (520, 403, 96, 2, 5, 14),
                    (520, 406, 93, 12, 2, 7),
                    (520, 406, 94, 8, 6, 6),
                    (520, 406, 95, 4, 10, 5),
                    (520, 406, 96, 0, 14, 4),
                    (520, 381, 96, 6, 3, 34),
                    *((0, 0, y, 0, 0, 1040 - y) for y in range(0, 1041, 260)),
                )
            ]
        elif panel_name in ("seven", "news"):
            records = [
                seven(g)
                for g in (
                    (520, 400, 97, 0, 0, 23),
                    (520, 403, 95, 6, 1, 15),
                    (520, 403, 96, 2, 5, 14),
                    (520, 406, 93, 12, 2, 7),
                    (520, 406, 94, 8, 6, 6),
                    (520, 406, 95, 4, 10, 5),
                    (520, 406, 96, 0, 14, 4),
                )
            ]
        elif panel_name == "wide":
            records = [exchange(8, y, 23, 1040 - y, 104) for y in range(0, 1041, 260)]
        elif panel_name == "tangent":
            grants = (
                0,
                13,
                312,
                313,
                380,
                381,
                520,
                521,
                659,
                660,
                727,
                728,
                1027,
                1040,
            )
            records = [exchange(3, x, 10, 1040 - x, 104) for x in grants]
        elif panel_name == "two_cuts":
            records = []
            slot = 5 if key[0] else 3
            for x in range(1041):
                if x % 260 == 0:
                    print(key[0], reverse, x, flush=True)
                trial = exchange(3, x, 10, 1040 - x, 5)
                cuts = []
                for words, raw in trial[2:]:
                    a, b = (bytes.fromhex(words[j]).count(slot) for j in (1, 4))
                    donor = bytes.fromhex(words[6])
                    debit = sum(donor.count(k) for k in range(3))
                    digest = sha256(
                        json.dumps([words, raw], separators=(",", ":")).encode()
                    ).hexdigest()
                    cuts.append(
                        [
                            a,
                            b,
                            debit,
                            len(donor) - debit,
                            len(raw[0]),
                            len(raw[1]),
                            digest,
                        ]
                    )
                keep = x in (0, 1, 2, 3, 5, 6, 10, 11, 58, 59, 317, 723)
                records.append([x, cuts, trial if keep else None])
        elif panel_name in ("both", "two"):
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
    if args and args[0] in (
        "--both",
        "--two",
        "--drift",
        "--three",
        "--reserve",
        "--phase",
        "--cycles",
        "--two_cuts",
        "--tangent",
        "--wide",
        "--six_cuts",
        "--news",
        "--seven",
    ):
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
