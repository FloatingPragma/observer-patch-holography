"""A late question on a restricted input. Bound a bit and construct a three-symbol control."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from math import comb, log
from pathlib import Path

import numpy as np

from . import arrival, question

PIN = "52c63b75084570be3e56a21dd11a197989b7c80cff78bf581361a79c49168211"
PADDED = "a8ea6671d4ac787a76c630bebb8b9ef9a8a838893c7523ca4cad2332221b9e2d"
RECEIPT = Path(__file__).with_suffix(".json")
BITS = np.array(list(product((0, 1), repeat=2)))


def forecast(suffix=""):
    out = []
    lenses = np.array([arrival.turn(5, s)[1] for s in (-1, 1)])
    for word in question.WORDS:
        assert sorted(word) == list("0002222")
        u = np.array([0, 1], complex)
        for k in word + suffix:
            turn = arrival.turn(1 if k == "0" else 0, -1)
            u = turn @ (turn @ u)
        out.append(abs(lenses @ u) ** 2)
    return np.array(out)


def classical(p):
    # Each symbol fixes the two possible answers. Enumerate all tables
    # using at most two distinct pairs, including constant encodings.
    successes = Counter()
    for table in product(range(4), repeat=4):
        if len(set(table)) <= 2:
            successes[int((BITS[list(table)] == BITS).sum())] += 1
    assert max(successes) == 6
    maps = ("0033", "0113", "0121", "0122", "0303", "0323", "0333", "1323", "2123")
    assert all(len(set(s)) <= 3 for s in maps)
    # Shared randomness picks a table independently of both inputs.
    # Within it only the index among <=3 distinct answers needs storing.
    basis = np.array([BITS[list(map(int, s))].ravel() for s in maps]).T
    matrix = np.vstack([np.ones(len(maps)), basis])
    weights = np.linalg.solve(matrix, np.r_[1, p.ravel()])
    assert min(weights) > 0.019 and abs(sum(weights) - 1) < 1e-13
    np.testing.assert_allclose(basis @ weights, p.ravel(), atol=1e-13, rtol=0)
    return dict(
        one_bit_counts={str(i): successes[i] for i in sorted(successes)},
        three_symbols=dict(zip(maps, weights.tolist(), strict=True)),
    )


def unpack(path, pin):
    raw = gzip.decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == pin
    runs = json.loads(raw)
    assert len(runs) == question.N
    return runs


def check_leg(leg, strict):
    assert all(len(r) == 2 and r in ([0, 0], [0, 1], [1, 0]) for r in leg[:-1])
    approved = leg[-1]
    n = 2 if strict else 1
    assert approved[:2] == [1, 1] and len(approved) == 2 + 2 * n
    assert all(k in (0, 1, 3) for k in approved[2 : 2 + n])
    assert all(k in range(5) for k in approved[2 + n :])


def guess(phase_tag):
    return int(phase_tag == 4)


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    p = forecast()
    np.testing.assert_allclose(forecast("000000"), p, atol=1e-13, rtol=0)
    expected = float(np.where(BITS, p, 1 - p).mean())
    assert 0.79553 < expected < 0.79554
    arms = unpack(question.ARCHIVE, PIN)
    matched = unpack(question.ARCHIVE.with_name("padded.json.gz"), PADDED)
    totals = Counter()
    counts = np.zeros((4, 2, 2), int)
    for i, (run, other) in enumerate(zip(arms, matched, strict=True)):
        m, guide, y, response = run
        tag = response[-1][-1]
        prediction = guess(tag)
        assert m == int(question.stream(i, 0).integers(4))
        assert y == int(question.stream(i, 2).integers(2))
        assert (question.WORDS[m][-1] == "0") == bool(BITS[m, 1])
        assert other[0] == m and other[1][:14] == guide and other[2:] == run[2:]
        assert len(guide) == 14 and len(other[1]) == 26
        for leg in other[1]:
            check_leg(leg, False)
        check_leg(response, True)
        counts[m, y] += (1, prediction)
        totals.update(
            correct=int(prediction == BITS[m, y]),
            trials=1,
            guide_offers=sum(map(len, guide)),
            extra_offers=sum(map(len, other[1][14:])),
            strict_offers=len(response),
            tick_5=sum(row[1] for row in response),
        )
    n, k = totals["trials"], totals["correct"]
    gain = k * log(expected / 0.75) + (n - k) * log((1 - expected) / 0.25)
    assert gain > log(100)
    tail = sum(comb(n, j) * 3**j for j in range(k, n + 1)) / 4**n
    return dict(
        pin=PIN, paired_pin=PADDED, predictions=p.tolist(),
        trials_and_tag4=counts.tolist(), totals=dict(totals),
        expected=expected, log_ratio=gain, tail=tail, controls=classical(p),
    )


def verify():
    data = collect()
    assert arrival.same(data, json.loads(RECEIPT.read_text()))
    return data


if __name__ == "__main__":
    data = collect()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(data, indent=1) + "\n")
    verify()
    print(data["totals"], data["log_ratio"], data["tail"])
