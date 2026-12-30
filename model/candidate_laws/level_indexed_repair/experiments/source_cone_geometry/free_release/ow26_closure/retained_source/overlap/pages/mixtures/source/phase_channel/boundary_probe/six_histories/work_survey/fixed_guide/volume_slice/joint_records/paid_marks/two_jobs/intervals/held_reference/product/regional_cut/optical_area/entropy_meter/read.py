"""Predict joint writer entropy from two parities on Z's own acknowledgement clock."""

from collections import Counter
from fractions import Fraction
from itertools import pairwise, product
from math import atanh, isclose, isqrt, log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
HELD = HERE.parents[3]
LAB = run_path(str(HELD / "read.py"))
load = LAB["J"]["load"]
REGION = run_path(str(HERE.parents[1] / "read.py"))


def entropy(counts):
    n = sum(counts)
    return -sum(k / n * log(k / n) for k in counts if k)


def clock_meter(dates):
    """Use only equality of parities, counting ordered pairs with replacement."""
    n = len(dates)
    hits = sum((a - b) % 2 == 0 for a, b in product(dates, repeat=2))
    coincidence = Fraction(hits, n * n)
    square = 2 * coincidence - 1
    contrast = Fraction(isqrt(square.numerator), isqrt(square.denominator))
    assert contrast**2 == square
    return coincidence, log(2) + entropy([1 + contrast, 1 - contrast])


def windows():
    old = load(HELD / "books.json.gz")
    data = load(HERE / "books.json.gz")
    panel = load(LAB["JOBS"] / "jobs.json.gz")["5"]
    assert (data["w"], data["peer"]) == (old["w"], old["peer"])
    assert all(data["roster"][k] == v for k, v in old["roster"].items())
    decoded = {
        key: LAB["read_specimen"](key, row, panel)[:2]
        for key, row in data["specimens"].items()
    }
    # Independently decode a neighbouring witness only when Z has a 21st-receipt tie.
    # The older regional instrument enrolled the 38th journal entry on Z's third door.
    neighbour = panel["roster"][str(panel["z"])]["doors"][2]
    witness_bits = {}
    for key, (_, date) in decoded.items():
        if date == 21:
            past = REGION["pasts"](data["specimens"][key], panel, date)["ack"]
            a = int(past[neighbour][37] % 8 >= 3)
            witness_bits[key] = (a, 1 - a)
        else:
            assert date in (20, 22)
            a = (date - 20) // 2
            witness_bits[key] = (a, a)
        assert witness_bits[key] == decoded[key][0]
    for mode in ("ordinary", "early"):
        start = old["windows"][f"{mode} 121-144"]["end"]
        for interval in ("145-168", "169-192"):
            window = data["windows"][f"{mode} {interval}"]
            assert window["start"] == start and len(window["driver"]) == 24
            for frame in window["driver"]:
                LAB["J"]["paired"](LAB["J"]["tapes"]([frame]), data["roster"])
            readings, end = LAB["SOURCE"]["settings"](
                window["driver"], data["w"], data["peer"], data["roster"], start
            )
            start = list(end)
            assert window["end"] == start
            accepted = [
                (i, a, b)
                for i, (a, b) in enumerate(pairwise(readings))
                if a[0] != b[0] and a[1] != b[1]
            ]
            values = {"paired": [], "original": [], "late": []}
            for (i, a, b), (slot, names) in zip(accepted, window["shots"], strict=True):
                assert slot == i
                assert names == [
                    f"{left}/{right} {timing}"
                    for left, right in ((a, b), (b, a))
                    for timing in ("EE", "LL")
                ]
                v = [(*decoded[name], witness_bits[name]) for name in names]
                values["paired"].extend(v[::2])
                values["original"].append(v[0])
                values["late"].extend(v[1::2])
            for arm, specimens in values.items():
                bits, dates, reconstructed = zip(*specimens, strict=True)
                assert Counter(reconstructed) == Counter(bits)
                date_entropy = entropy(Counter(dates).values())
                unresolved = Fraction(dates.count(21), len(dates))
                coincidence, reported = clock_meter(dates)
                counts = Counter(bits)
                observed = entropy(counts.values())
                assert date_entropy - 1e-12 <= observed
                assert observed <= date_entropy + unresolved * log(2) + 1e-12
                if arm == "paired":
                    assert counts[0, 0] == counts[1, 1]
                    assert counts[0, 1] == counts[1, 0]
                    assert isclose(reported, observed)
                elif arm == "late":
                    assert set(dates) == {20} and counts == {(0, 0): len(bits)}
                    assert isclose(reported - observed, log(2))
                else:
                    assert reported >= observed - 1e-12
                print(
                    mode,
                    interval,
                    arm,
                    len(dates),
                    coincidence,
                    f"predicted {reported:.9f}, observed {observed:.9f}, witness fraction {unresolved}",
                )


def response_bound():
    # Reconstruct four reference contrasts from the actual factorial preparations.
    source = load(HERE.parents[2] / "books.json.gz")
    panel = load(LAB["JOBS"] / "jobs.json.gz")["5"]
    decoded = {
        name: LAB["read_specimen"](name, specimen["report"], panel)[0]
        for name, specimen in source["specimens"].items()
    }
    samples = {
        arm: [
            decoded[name]
            for slot in source["paths"].values()
            for name in slot[arm]
            if name.endswith(" EE")
        ]
        for arm in ("direct", "crossed", "product")
    }
    controls = [
        samples["direct"],
        samples["crossed"],
        samples["direct"] + samples["product"],
        samples["crossed"] + samples["product"],
    ]

    def contrast(sample):
        return Fraction(sum(1 if a == b else -1 for a, b in sample), len(sample))

    assert [contrast(s) for s in controls] == [
        Fraction(3, 4),
        Fraction(-3, 4),
        Fraction(1, 4),
        Fraction(-1, 4),
    ]
    # The even part of any cubic area contributes B*x^2 to the slope
    # toward the product. Equal and opposite residuals attain the minimax bound.
    a, b = 1 / 4, 3 / 4
    coefficient = (a * atanh(a) + b * atanh(b)) / (a * a + b * b)

    def residual(x):
        return x * atanh(x) - coefficient * x * x

    bound = 3 / 80 * log(Fraction(189, 125))
    assert isclose(residual(b), bound) and isclose(residual(a), -bound)
    print(
        f"Sharp maximum-residual lower bound: {bound:.9f} nats per unit product mixture."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    windows()
    response_bound()
