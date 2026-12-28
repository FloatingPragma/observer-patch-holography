"""Read both owners' paid replies and compare calibrated source slopes exactly."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import lcm, log
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read_pairs import (  # noqa: E402
    DONORS,
    after_source,
    bits_match,
    book,
    compare,
    incidence,
    load,
    regional_check,
    source_archive,
)  # noqa: E402


def final_receipts(state, raw, expect):
    rows, _, _, issued, got, _, _ = incidence(state, book(raw))
    assert issued.keys() == got.keys()
    assert len(got) == 3 * (1 + int(expect))
    r = sorted((rows[idx], ticket) for ticket, idx in got.items() if rows[idx][0] == 30)
    assert [t[0] for _, t in r] == ([15, 51] if expect else [51])
    return [[list(t), row[2]] for row, t in r]


def decode(cold, archive, label, arm):
    masks = tuple(map(int, label))
    st = after_source(cold, book(archive[str(masks[0])]["words"]))
    first = bits_match(st, masks[0])
    signs = []
    for m, stage in zip(masks[1:], arm["stages"], strict=True):
        marked = after_source(st, book(stage["separator"]))
        current = after_source(marked, book(stage["source"]))
        bits = bits_match(current, m, st)
        regional_check(marked, stage["source"], bits)
        st, agree, _ = compare(
            current, stage["comparison"], {h: first[h] ^ bits[h] for h in DONORS}
        )
        signs.append(int(not agree))
        if "clear" in stage:
            st = after_source(st, book(stage["clear"]))
    odd = sum(signs) % 2
    full = final_receipts(st, arm["final"], odd)
    short = final_receipts(st, arm["forget"], signs[-1])
    assert (len(full) - 1, len(short) - 1) == (sum(masks) % 2, masks[0] ^ masks[-1])
    return dict(
        two=signs[0],
        four=len(full) - 1,
        forget=len(short) - 1,
        receipts=full,
        forgetReceipts=short,
    )


def polynomial(outcomes, field):
    # Each independently renewed sign contributes a factor (1±t)/2.
    coeff = [Q(0)] * 5
    for label, rec in outcomes.items():
        term = [Q(rec[field], 16)]
        for c in label:
            sign = 1 if c == "0" else -1
            term = [
                a + b
                for a, b in zip(term + [0], [0] + [sign * v for v in term], strict=True)
            ]
        coeff = [a + b for a, b in zip(coeff, term, strict=True)]
    return coeff


def derivative(poly, t):
    return sum(i * poly[i] * t ** (i - 1) for i in range(1, len(poly)))


def check():
    source = source_archive(1502)
    cold = {int(k): v for k, v in source["sites"].items()}
    outcomes = {
        label: decode(cold, source["modes"]["location"]["runs"], label, arm)
        for label, arm in load(HERE / "books.json.gz").items()
    }
    words = list(product("01", repeat=4))
    assert set(outcomes) == {"".join(w) for w in words}
    pol = {k: polynomial(outcomes, k) for k in ("two", "four", "forget")}
    assert pol["two"] == pol["forget"] == [Q(1, 2), 0, Q(-1, 2), 0, 0]
    assert pol["four"] == [Q(1, 2), 0, 0, 0, Q(-1, 2)]

    # Either group gives every three-sign projection the same distribution.
    groups = [[w for w in words if sum(map(int, w)) % 2 == k] for k in (0, 1)]
    for inds in combinations(range(4), 3):
        marginal = [Counter(tuple(w[i] for i in inds) for w in grp) for grp in groups]
        assert marginal[0] == marginal[1] and set(marginal[0].values()) == {1}
    control = {
        k: [sum(outcomes["".join(w)][k] for w in grp) for grp in groups] for k in pol
    }
    assert control == dict(two=[4, 4], four=[0, 8], forget=[4, 4])

    # Coefficients of ln 3 and ln 7 respectively. B+2·D·t² = atanh(t)/t
    # at t=1/2 and 3/4. Evaluate both positive and negative references.
    b = (Q(9, 5), Q(-8, 15))
    d = (Q(-8, 5), Q(16, 15))
    a, c = Q(1, 2), Q(3, 4)
    readings = {}
    for t in (-c, -a, a, c, Q(7, 8)):
        neg = [
            -(v * derivative(pol["two"], t) + w * derivative(pol["four"], t))
            for v, w in zip(b, d, strict=True)
        ]
        if abs(t) in (a, c):
            axis = 0 if abs(t) == a else 1
            target = [Q(0), Q(0)]
            target[axis] = Q(1 if t > 0 else -1, 2)
            assert neg == target
        else:
            # atanh(7/8) = ln(15)/2. Check the sign of the discrepancy
            # by exponentiating an integer multiple of the log combination.
            den = lcm(neg[0].denominator, neg[1].denominator, 2)
            ratio = Q(15) ** (den // 2) / (
                Q(3) ** int(den * neg[0]) * Q(7) ** int(den * neg[1])
            )
            assert ratio > 1
        readings[str(t)] = list(map(str, neg))
    return dict(
        paidWords=outcomes,
        probabilityPolynomials={k: list(map(str, v)) for k, v in pol.items()},
        equalTripleControls=control,
        negativeSlopesInLog3Log7=readings,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    data = check()
    raw = json.dumps(data, indent=2) + "\n"
    dest = HERE / "readings.json"
    if args.record:
        dest.write_text(raw)
    assert dest.read_text() == raw
    co = list(map(Q, data["negativeSlopesInLog3Log7"]["7/8"]))
    print(
        "Four reference slopes certified. Reserved normalized mismatch at 7/8:",
        0.5 * log(15) - sum(float(w) * log(n) for w, n in zip(co, (3, 7), strict=True)),
    )
