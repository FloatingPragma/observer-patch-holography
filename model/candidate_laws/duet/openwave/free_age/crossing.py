"""How much extra phase per paid crossing is compatible with the readings?"""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet.receipts import same
from . import (
    carrier,
    delay,
    frequency,
    guided,
    meter,
)

B = carrier.BETA
NAMES = ("all", "bill", "out", "back")
RECEIPT = Path(__file__).with_suffix(".json")


def payments(book):
    pairs = carrier.apparatus()[0]
    holder = 0
    costs = []
    for row in book[1]:
        kind, k, _, _, outcome, before, after = row[:7]
        if kind or carrier.flight.OUT[outcome] != "odd" or len(row) != 9:
            continue
        a, b = pairs[k]
        if holder in (a, b):
            bill = sum(before) - sum(after)
            assert bill == (2 if holder == 0 else -2)
            costs.append(bill // 2)
            holder = a + b - holder
    assert holder == sum(costs) == 0
    return costs


def coefficients(own, tag, costs):
    # One column per monomial, one polynomial vector per hypothesis.
    v = np.zeros((4, 3, len(costs) + 1), complex)
    v[:, 0, 0] = 1
    j = 0
    for i, (h, ready, price, turn) in enumerate(own):
        if ready:
            v[:, 0] *= carrier.STEP
            v[:, 1:] *= np.exp(-1j * B)
        else:
            v[:, 1:] *= carrier.wait(price)
        if i + 1 < len(own) and own[i + 1][0] != h:
            assert ready and turn
            s = costs[j]
            j += 1
            # For a negative bill shift ground instead of excited.
            # This removes a common phase and avoids Laurent powers.
            v[0, 1:] = np.roll(v[0, 1:], 1, axis=1)
            if s == 1:
                v[1:3, 1:] = np.roll(v[1:3, 1:], 1, axis=2)
            else:
                v[1, 0] = np.roll(v[1, 0], 1)
                v[3, 1:] = np.roll(v[3, 1:], 1, axis=1)
        if turn:
            v = carrier.mix(*turn) @ v
    assert j == len(costs)
    return v[:, tag]


def profile(coeffs):
    # The existing inverter compares with B. Translate x = w-B.
    shifted = [a * np.exp(1j * B * np.arange(len(a))) for a in coeffs]
    result = frequency.invert(shifted)
    result["bands"] = [[a - B, b - B] for a, b in result["bands"]]
    result["best_sampled_offset"] = result.pop("best_sampled_step") - B
    x = np.array([-B, -B / 2, 0, B / 2, B])
    gain, _ = frequency.bound(list(frequency.bins(shifted)), B + x, 0)
    assert abs(gain[2]) < 1e-8
    result["offset_over_B"] = (x / B).tolist()
    result["log_gain"] = gain.round(8).tolist()
    return result


def collect(books):
    counts = Counter()
    active = {name: [] for name in NAMES}
    for book in books:
        own, tag, _, moves = carrier.track(book, counts, Counter(), Counter())
        prices = payments(book)
        assert len(prices) == moves
        if not moves:
            continue
        base = meter.read(own, tag)[0][0]
        for key, a in zip(NAMES, coefficients(own, tag, prices), strict=True):
            assert abs(abs(a.sum()) ** 2 / base - 1) < 1e-9
            a = np.trim_zeros(a)
            if len(a) > 1:
                active[key].append(a)
    return dict(counts=counts, tests={key: profile(a) for key, a in active.items()})


def run():
    if not __debug__:
        raise RuntimeError("Use assertions")
    raw = gzip.decompress(delay.PATH.read_bytes())
    assert sha256(raw).hexdigest() == guided.PIN
    return dict(free=collect(carrier.books()), guided=collect(json.loads(raw)))


if __name__ == "__main__":
    result = run()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(result, indent=1) + "\n")
    assert same(result, json.loads(RECEIPT.read_text()))
    for group, record in result.items():
        for name, test in record["tests"].items():
            print(group, name, test["bands"], test["log_gain"])
