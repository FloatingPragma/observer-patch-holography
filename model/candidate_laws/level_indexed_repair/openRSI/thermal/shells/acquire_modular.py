"""Capture equal-budget controls with the registered native service."""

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
KEYS = [(pr, 0, 0, 0, 113, 118) for pr in (False, True)]
SITES = (3, 10, 8, 21, 38, 23)
MENU = [(x, 1040 - x, 0, 0, 0, 0) for x in (0, 115, 116, 312, 520, 662, 663, 728, 1040)]
MENU += [(520, 463, 48, 0, 7, 2), (520, 472, 39, 8, 0, 1)]


EXTRA = [(520, 400, 97, 0, 0, 23), (520, 406, 96, 0, 14, 4)]


MIDDLE = (520, 403, 95, 6, 1, 15)
THREE = {150: (1, 1), 147: (17, 23), 144: (21, 29)}


def capture(extra=False, report=False, three=False):
    keys = KEYS
    for name, digest in PLAN["sha256"].items():
        assert sha256((LAW / name).read_bytes()).hexdigest() == digest, name
    if report:
        mod = run_path(str(HERE / "modular_source.py"))
        original = mod["W"]["R"]["read"](HERE / "rate_transfer.json.gz", mod["EXTRA"])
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

        def tell(trial, amount, together, first=1, threshold=1):
            payer = int(idx[10])
            test = reserve(trial, {payer: amount})
            lo = credits(test)
            start = positions(test)
            trigger = None
            if together or amount == 1:
                advance_reserved(test, {payer: amount}, reverse=reverse)
            else:
                count = int(test.debit[payer])
                advance_reserved(test, {payer: first}, limit=0, reverse=reverse)
                for _ in range(100):
                    advance_reserved(test, limit=1, reverse=reverse)
                    if int(test.debit[payer]) >= count + threshold:
                        break
                assert int(test.debit[payer]) >= count + threshold
                trigger = positions(test)[loc.index(payer)] - start[loc.index(payer)]
                advance_reserved(test, {payer: amount - first}, reverse=reverse)
            assert test.settled and not test.remaining
            assert all(test.stock[u] == 1 for u in loc)
            marks = [
                test.front[1 - i, a:b].tolist()
                for i, (a, b) in enumerate(zip(lo, credits(test), strict=True))
            ]
            return [amount, together, trigger, new(test, start), marks]

        def exchange(amounts):
            laps = 104
            batch = {int(idx[u]): x for u, x in zip(SITES, amounts, strict=True) if x}
            trial = reserve(bank, {i: x * laps for i, x in batch.items()})
            record = [list(amounts), credits(trial)]
            for _ in range(laps):
                start = positions(trial)
                lo = credits(trial)
                advance_reserved(trial, batch, reverse=reverse)
                for u, cut in zip(loc, start, strict=True):
                    if u in batch:
                        assert trial.funding_log[u, cut] == (batch[u],)
                assert trial.settled and all(trial.stock[u] == 1 for u in loc)
                hi = credits(trial)
                marks = [
                    trial.front[1 - i, left:right].tolist()
                    for i, (left, right) in enumerate(zip(lo, hi, strict=True))
                ]
                record.append([new(trial, start), marks])
            assert not trial.remaining
            if report:
                code = 3 + mod["W"]["SLOTS"][key[0], 10].index(23)
                payer = int(idx[10])
                if three:
                    total = (
                        trial.words(payer)[positions(bank)[loc.index(payer)] :]
                        .tobytes()
                        .count(code)
                    )
                    label, rest = divmod(total, 104)
                    assert rest == 0
                    menu = [label] + [q for q in THREE if q != label]
                    runs = [[q, tell(trial, 23, False, *THREE[q])] for q in menu]
                    runs.extend(
                        [q, tell(trial, n, False, *THREE[q])]
                        for n in (19, 20)
                        for q in (150, 147)
                    )
                    return [record, label, runs]
                message = (
                    trial.words(payer)[positions(bank)[loc.index(payer)] :]
                    .tobytes()
                    .count(code)
                    > 147 * 104
                )
                runs = [
                    tell(trial, n, bit)
                    for n in range(1, 41)
                    for bit in (message, not message)
                ]
                return [record, message, runs]
            return record

        records = [
            exchange(row)
            for row in (EXTRA + [MIDDLE] if three else EXTRA if extra else MENU)
        ]
        if report:
            assert [row[0] for row in records[:2]] == original[int(key[0])][1:]
            if three:
                middle = records[2][0]
            records = [[row[1], row[2]] for row in records]
            if three:
                records.insert(0, middle)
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
    three = args[:1] == ["--three"]
    report = three or args[:1] == ["--report"]
    extra = report or args[:1] == ["--transfer"]
    if extra:
        args.pop(0)
    if not __debug__ or args not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    raw = json.dumps(capture(extra, report, three), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    target = HERE / ("rate_transfer.json.gz" if extra else "modular_source.json.gz")
    if report:
        target = HERE / "paid_report.json.gz"
    if three:
        target = HERE / "three_replies.json.gz"
    if args:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
