"""Settle four complete two-word histories and buy their boundary comparisons."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "apparatus.py"))
A = run_path(str(HERE.parent / "acquire.py"))


def train(opening, sites, dose, chart):
    a, b, y, z = sites[:4]
    grads = {a: dose, b: dose}
    pooled = A["N"]["reserve"](opening, grads)
    A["N"]["advance_reserved"](pooled, grads)
    assert pooled.settled
    before = A["fresh"](opening, pooled, chart)
    samples = {}
    for h, state in ((y, opening), (z, pooled)):
        samples[str(h)] = [
            A["fresh"](state, A["release"](state, buyer, dose + 1), chart)
            for buyer in (a, b)
        ]
    return dict(pooled=before, samples=samples)


def record(level):
    _, chart, sites, dose, bands, packet, _ = M["calibration"](level)
    a, b, y, z, observer = sites[:5]
    _, _, _, preps = A["specimens"](level)
    opening = preps[f"{a}/1"][2]
    release, fresh = A["release"], A["fresh"]
    four = [a, b, y, z]
    watched = {
        v for h in four for ports in chart[h] for v in ports if v in chart
    } | set(four)

    # Preserve paid facts on all work homes for the fit to the total order.
    def clocks(bank):
        return {h: [int(bank.credit[h]), int(bank.debit[h])] for h in chart}

    def inspect(bank, home, stock, homes):
        child = release(bank, home, stock)
        return child, fresh(bank, child, homes)

    def purchase(bank):
        zero = inspect(bank, a, 0, watched)[1]
        return {
            "zero": zero,
            **{
                f"{h}/{n}": inspect(bank, h, n, watched)[1]
                for h in four
                for n in (96, 192)
            },
        }

    training = M["LAB"]["load"](HERE / "training.json.gz")[str(level)]
    assert training == train(opening, sites, dose, chart)
    sensor = M["sensor"](training, y, z)
    records = {}
    for left, right in M["PAIR"]:
        bank = opening
        steps = []
        for bit in (left, right):
            for h in (a, b) if bit == 0 else (b, a):
                bank, book = inspect(bank, h, dose, chart)
                steps.append(book)
        survey = purchase(bank)
        bits = []
        for reader, pulse in ((y, 0), (z, 2)):
            count = sum(
                v % 8 >= 3 for v in bytes.fromhex(steps[pulse].get(str(reader), ""))
            )
            whole = b"".join(bytes.fromhex(s.get(str(reader), "")) for s in steps)
            pos, words = sensor[reader]
            digit = words.index(whole[pos] % 8)
            assert digit == M["decode"](count, bands[reader])
            bits.append(digit)
        report = []
        for sender, amount in ((y, 1 + bits[0]), (z, 1 + 2 * bits[1])):
            bank, book = inspect(bank, sender, packet * amount, chart)
            report.append(book)
        records[f"{left}{right}"] = dict(steps=steps, survey=survey, report=report)
    return dict(
        prior=clocks(opening), silent=inspect(opening, a, 0, chart)[1], runs=records
    )


if __name__ == "__main__":
    flags = set(sys.argv[1:])
    if not __debug__ or flags - {"--record", "--training"}:
        raise SystemExit("Enable assertions.")
    if "--training" in flags:
        book = {}
        for level in (1, 2):
            _, chart, sites, dose, *_ = M["calibration"](level)
            preps = A["specimens"](level)[-1]
            book[level] = train(preps[f"{sites[0]}/1"][2], sites, dose, chart)
        filename = "training.json.gz"
    else:
        book = {n: record(n) for n in (1, 2)}
        filename = "books.json.gz"
    A["LAB"]["archive"](HERE / filename, book, "--record" in flags)
