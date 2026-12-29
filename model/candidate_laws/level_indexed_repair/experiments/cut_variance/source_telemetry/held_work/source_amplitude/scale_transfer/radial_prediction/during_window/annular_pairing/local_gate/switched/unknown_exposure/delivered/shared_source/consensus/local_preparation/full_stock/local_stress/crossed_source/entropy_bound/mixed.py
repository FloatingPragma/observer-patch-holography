"""Which entropy differences can a five-sweep transfer tolerate at the early rim?"""

from argparse import ArgumentParser
from decimal import Decimal, localcontext
from fractions import Fraction as Q
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
source = run_path(str(HERE / "read.py"))
BOUNDARY = HERE.parents[4] / "boundary_record"


def certify(numer, denom, divisor):
    """Outward interval for ln(numer/denom)/divisor with an exact power of two removed."""
    ratio = Q(numer, denom)
    assert ratio > 1
    power = max(0, numer.bit_length() - denom.bit_length())
    if ratio < 2**power:
        power -= 1
    reduced = ratio / 2**power
    assert 1 <= reduced < 2
    # Enclose the remainder using small rationals before applying the log series.
    scale = 10**14
    mantissa = Q(int(reduced * scale), scale)
    approx = source["CAPACITY"]["log_enclosure"]
    lower, upper = approx(Q(2))
    a = approx(mantissa)[0] if mantissa > 1 else 0
    b = approx(mantissa + Q(1, scale))[1]
    return ((power * lower + a) / divisor, (power * upper + b) / divisor)


def run():
    atoms, _, _ = source["acquire_menu"]()["annulus"]
    delta = {"peer-stamp": -5, "zero-defer": 5, "receipt/1": 5, "two-defer": -5}
    initial = {g: v[0] for g, v in source["GATES"].items()}
    final = {g: n + delta.get(g, 0) for g, n in initial.items()}
    assert min(final.values()) > 0
    for homes in (source["ZERO"], set(initial) - source["ZERO"]):
        assert sum(initial[h] for h in homes) == sum(final[h] for h in homes)
    pm, qm = [
        [sum(q[g] for m, g in atoms if m == i) for i in range(16)]
        for q in (initial, final)
    ]
    assert sum(pm) == sum(qm) == 1536
    assert [
        (i, b - a) for i, (a, b) in enumerate(zip(pm, qm, strict=True)) if a != b
    ] == [(8, -5), (10, 5)]
    marg = source["FINE"]["marginals"]
    assert [b - a for a, b in zip(marg(pm), marg(qm), strict=True)] == [0, 5, 0, 0]
    earlier = source["FINE"]["load"](BOUNDARY / "books.json.gz")["localClasses"][
        "annulus"
    ]
    short = source["FINE"]["load"](BOUNDARY / "short.json.gz")
    yes = {i for i in range(16) if short[str(i)]["early103"] == "fd"}
    assert yes == {2, 3, 10, 11} and all(
        short[str(i)]["early103"] in ("", "fd") for i in range(16)
    )
    distinct = {}
    for home, stages in earlier.items():
        group = next(c for c in stages["early"] if 10 in c)
        if 8 not in group:
            distinct[int(home)] = sum(pm[i] for i in group)
    assert {h for h, v in distinct.items() if v == 192} == {47, 103}
    assert sum(pm[i] for i in yes) == 192 and sum(qm[i] for i in yes) == 197
    n = 1536

    def ratio(u, b, k):
        return Q(u**u * b**b, (u - k) ** (u - k) * (b + k) ** (b + k))

    raw = ratio(572, 192, 5)
    after_one_bit = raw / 2**5
    after_two_bits = raw / 4**5
    assert after_one_bit > 1 > after_two_bits
    e = certify(after_one_bit.numerator, after_one_bit.denominator, n)
    assert Q(12408976, 10**10) < e[0] < e[1] < Q(12408978, 10**10)
    assert ratio(572, 282, 5) > 2**5 > ratio(572, 283, 5)
    with localcontext() as ctx:
        ctx.prec = 40
        maximum_bits = (Decimal(raw.numerator).ln() - Decimal(raw.denominator).ln()) / (
            5 * Decimal(2).ln()
        )
    bit_gain = ratio(n - 192, 192, 5)
    return dict(
        admissions=n,
        attempts=16 * sum(initial.values()),
        originalPlacementCounts=[marg(pm), marg(qm)],
        sharedBitCounts=[192, 197],
        earlyBoundaryAcceptCounts=distinct,
        actualBitEntropyGainNats=source["CAPACITY"]["show"](
            certify(bit_gain.numerator, bit_gain.denominator, n), 10**11
        ),
        oneBitLowerBoundNats=source["CAPACITY"]["show"](e, 10**11),
        entropyDifferenceThresholdBits=str(round(maximum_bits, 10)),
        largestOneBitAcceptCount=282,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    data = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    file = HERE / "mixed.json"
    if args.record:
        file.write_text(data)
    assert data == file.read_text()
    print(
        "Verified the early rim flag, the five funded transfers, the one-bit margin and the two-bit counterexample."
    )
