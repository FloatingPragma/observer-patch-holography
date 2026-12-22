"""Compare counts at 13 with closed expressions on the short routes."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

TAIL = 0.01 / 2000
SHA = "f2d21d8ad101814cbefecee34428af45a77c46cc14722ffafc8cd8866b765b36"
SHELLS = (
    (0,),
    (1, 4, 6),
    (2, 5, 3, 7, 15, 16),
    (9, 19, 8, 17, 10, 11),
    (18, 14, 12),
    (13,),
)


def load():
    raw = gzip.decompress(Path(__file__).with_name("packets.gz").read_bytes())
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("Check replay")
    return json.loads(raw)


def interval(k, n):
    if not 0 <= k <= n or not n:
        raise ValueError("Missing or invalid denominator")
    return (
        beta.ppf(TAIL, k, n - k + 1) if k else 0.0,
        beta.isf(TAIL, k + 1, n - k) if k < n else 1.0,
    )


def forecast(payment, shell, mode, stop):
    slots = {"bare": 1, "hand": 2, "answer": 3, "price": 5}[mode]
    if stop not in (5, 6):
        raise ValueError("Use only the first two arrivals")
    p = np.exp((np.sqrt(5) - 3) / 32 - 19 / 64 * (np.arange(1, 5) == shell))
    angle = p * payment / 64
    h = p**2 * np.sinc(angle / np.pi)
    c = 2 * h / 3
    scale = np.prod(c)
    a = scale if stop == 5 else scale * (c[1] + c[2])
    stay = np.zeros(4) if stop == 5 else scale * 2 * (np.cos(angle) - h)
    if mode == "bare":
        return np.array([(a + stay.sum()) ** 2])
    if mode == "hand":
        z = a + stay @ np.exp(1j * angle)
        return (z.real + np.array([1, -1]) * z.imag) ** 2 / 2
    word = np.zeros(slots, complex)
    word[0] = a
    for i, rate in enumerate(p):
        j = 3 if mode == "price" and i + 1 == shell else 1
        word[j] += stay[i] * rate ** (0.5 - 1j)
        word[j + 1] += stay[i] * np.sqrt(1 - rate)
    return abs(word) ** 2


def stationary(reports):
    totals = []
    for r in reports:
        bits = [bytes.fromhex(v) for v in r["faces"].values()]
        if len(bits) != 3 or any(len(b) != 512 for b in bits):
            raise ValueError("Missing face")
        totals.append(sum(int.from_bytes(b, "big").bit_count() for b in bits))
    return totals


def pairs(counts):
    """Two prices in order and two answers in order, counted separately."""
    tables = {prices: Counter() for prices in product(range(2), repeat=2)}
    for index, n in counts.items():
        if index < 5:
            continue
        if index >= 21:
            raise ValueError("Too many stays")
        left, right = divmod(index - 5, 4)
        tables[left // 2, right // 2][left % 2, right % 2] += n
    return tables


def compare(panel):
    payment, shell = panel["preparation"]
    reports = panel["reports"]
    bands = {}
    rates = np.exp((np.sqrt(5) - 3) / 32 - np.array([0, 19 / 64]))

    def check(key, k, n, expected):
        lo, hi = interval(k, n)
        if not lo <= expected <= hi:
            raise ValueError((key, k, n, expected, lo, hi))
        bands[key] = (k, n, lo, hi)

    for i, k in enumerate(stationary(reports)):
        check(("home", i), k, 12288, rates[int(shell != 0 and i in SHELLS[shell])])

    for mode, stop, n, _, hist in reports[13]["stops"]:
        counts = Counter({int(i): k for i, k in hist.items()})
        total = sum(counts.values())
        if stop == 7:
            if mode != "price":
                continue
            for prices, outcomes in pairs(counts).items():
                size = sum(outcomes.values())
                if not size:
                    bands["empty", prices] = None
                    continue
                a, b = rates[list(prices)]
                for (i, j), p in np.ndenumerate(np.outer([a, 1 - a], [b, 1 - b])):
                    check(("pair", prices, i, j), outcomes[i, j], size, p)
            continue
        exact = forecast(payment, shell, mode, stop)
        if set(counts) - set(range(len(exact))):
            raise ValueError("Unexpected word")
        check((mode, stop, "all"), total, n, exact.sum())
        for i, p in enumerate(exact):
            check((mode, stop, i), counts[i], n, p)
        if mode == "hand":
            check((mode, stop, "plus"), counts[0], total, exact[0] / exact.sum())
        if mode in ("answer", "price") and stop == 6:
            check(
                (mode, 6, "ready"),
                counts[1] + counts[3],
                total - counts[0],
                exact[1::2].sum() / exact[1:].sum(),
            )
            if mode == "price":
                for i in range(1 + int(bool(shell))):
                    j = 1 + 2 * i
                    check(("rate", i), counts[j], counts[j] + counts[j + 1], rates[i])
    return bands


if __name__ == "__main__":
    for record in load():
        print(record["preparation"])
        for name, result in compare(record).items():
            if name[-1] in ("plus", "ready", "all") or name[0] in ("rate", "empty"):
                print(name, result)
