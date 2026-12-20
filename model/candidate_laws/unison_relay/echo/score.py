"""Score the one-word decoder, then audit its physical route from deliveries."""

from collections import Counter
import json
from math import pi, sqrt

import numpy as np
from scipy.stats import binom

from ...unison_reply import front, packet
from .. import trace, fresh
from . import acquire


def local(contacts, partners):
    """Exactly three local words and their partner labels on the fourth write."""
    (slot,) = np.flatnonzero(partners == 14)
    return int(contacts[slot])


def guess(word):
    return {28: 0, 40: 1}.get(word, -1)


def panel(data, mode):
    words = []
    for k in range(acquire.N):
        i, t, _ = data[f"{mode}-{k}"]
        words.append(local(front._words(i)[3, 13], t["lab"][3, 13]))
    guesses = list(map(guess, words))
    bits = acquire.settings()
    correct = sum(x == b for x, b in zip(guesses, bits, strict=True))
    return dict(
        n=len(bits),
        correct=correct,
        unsupported=guesses.count(-1),
        tail_upper=float(binom.sf(correct - 1, len(bits), 0.5)),
        words=words,
        counts=[
            dict(
                sorted(
                    Counter(
                        str(w) for w, b in zip(words, bits, strict=True) if b == j
                    ).items()
                )
            )
            for j in (0, 1)
        ],
    )


def fourth(first, bits):
    """Infer the return from 19's appointment and four earlier/simultaneous winners."""
    k, five, m, n = map(int, bits)
    # Load of 14 after 10, plus the load at 19 just before meeting 14.
    total = 2 - k + (0 if first else 1 - five)
    y = total // 2 + total % 2 * m
    x = (1 + y) // 2 + (1 + y) % 2 * n
    return 27 + 9 * y + 3 * x + (1 + y - x)


def verify_prefix(arm, base, pulse):
    i, t, h = arm
    b, u, v = base
    lab = t["lab"]
    w = front._words(i)
    np.testing.assert_array_equal(w[:3], front._words(b)[:3])
    np.testing.assert_array_equal(h[:2], v[:2])
    np.testing.assert_array_equal(np.flatnonzero(h[2]), [2, 5, 11, 13, 14])
    np.testing.assert_array_equal(h[2, [2, 11, 13]], [-1, -1, -1])
    np.testing.assert_array_equal(lab[2, 13], [14, 12, 18])
    np.testing.assert_array_equal(lab[2, 14], [13, 19, 10])
    np.testing.assert_array_equal(lab[2, 19], [14, 5, 9])
    np.testing.assert_array_equal(lab[2, 5], [1, 19, 15])
    np.testing.assert_array_equal([w[2, 13, 0], w[2, 14, 1], w[2, 5, 1]], [12, 22, 12])
    for k in ("hi", "rate", "close", "lab"):
        np.testing.assert_array_equal(t[k][:3], u[k][:3])
    delta = np.zeros_like(t["lo"][:3])
    delta[2, 16] = sqrt(12) * pulse * 2 * pi / 3
    np.testing.assert_allclose(t["lo"][:3] - u["lo"][:3], delta, rtol=0, atol=1e-13)
    if not t["lo"][2, 16] > t["hi"][2, 16]:
        raise ValueError("different comparison")
    # The first appointment at 19 is set by the previous signs. Check
    # the route to 13, including the occupancy of the other three contacts.
    first = h[2, 5] > 0 and h[2, 14] < 0
    np.testing.assert_array_equal(lab[3, 19], [14, 5, 9] if first else [5, 14, 9])
    np.testing.assert_array_equal(lab[3, 14], [10, 19, 13])
    np.testing.assert_array_equal(lab[3, 13], [18, 14, 12])
    np.testing.assert_array_equal(w[3, 13, 0], 40)
    np.testing.assert_array_equal([lab[3, x, 0] for x in (10, 5)], [14, 19])
    coins = t["lo"][3, acquire.EDGES] > t["hi"][3, acquire.EDGES]
    word = local(w[3, 13], lab[3, 13])
    if word != fourth(first, coins):
        raise ValueError("return not explained by the four recorded comparisons")
    return word, coins.astype(int).tolist()


def audit_draws(arm, pulse, mode, n):
    i, t, h = arm
    p = trace.probabilities((i, t, np.zeros_like(h)), origin=3)
    draws = acquire.source(pulse, mode, n)([fresh.SEED, 638])
    for k, signs in enumerate(h):
        mask = signs != 0
        z = draws.random(np.count_nonzero(mask))
        np.testing.assert_array_equal(signs[mask], np.where(z < p[k, mask], 1, -1))
        np.testing.assert_array_equal(p[k, ~mask], 0)
    return p[2, 5]


def report():
    data = dict(acquire.load())
    panels = {mode: panel(data, mode) for mode in ("fixed", "fresh")}
    with np.load(fresh.DATA, allow_pickle=False) as f:
        base = packet.unpack(f, "p2-0")
    cases = json.loads(acquire.BOOK.read_bytes())["cases"]
    controls = {}
    orders = [[], []]
    gaps = []
    for key, pulse, mode, n in acquire.cases():
        arm = data[key]
        i, t, h = arm
        word, bits = verify_prefix(arm, base, pulse)
        plus = float(audit_draws(arm, pulse, mode, n))
        if mode == "order":
            if int("".join(map(str, bits)), 2) != n:
                raise ValueError("wrong pattern")
            orders[pulse].append(word)
        if mode not in ("fresh", "order"):
            if bits != [1, 0, 0, 0]:
                raise ValueError("changed return winners")
            gain = word // 3 % 3 - word // 27
            close = float(t["close"][3, 16])
            gaps.append(close - gain)
            if mode != "fixed":
                controls[key] = dict(
                    p5=plus,
                    sign5=int(h[2, 5]),
                    sign14=int(h[2, 14]),
                    word=word,
                    visits=t["lab"][3, 19].tolist(),
                    gain=gain,
                    close=close,
                    writes=len(h),
                )
    p, q = [controls[f"native-{k}"]["p5"] for k in (0, 1)]
    return dict(
        receipt=packet.digest(acquire.BOOK),
        settled=len(data),
        distinct=len({v["seals"][0]["active_sha256"] for v in cases.values()}),
        seals=sum(len(v["seals"]) for v in cases.values()),
        active_writes=sum(v["writes"] for v in cases.values()),
        controls=controls,
        orders=orders,
        close_residual_span=float(np.ptp(gaps)),
        forecast_fixed=0.5 + (p - q) / 2,
        forecast_fresh=0.5 * ((1 + p) / 16 + 0.75),
        best_fresh_word=0.5 + (p - q) / 16,
        panels=panels,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
