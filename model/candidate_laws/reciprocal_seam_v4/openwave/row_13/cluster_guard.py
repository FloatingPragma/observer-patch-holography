"""Three occupied places. Two-sided escape versus a directed earlier excursion."""

import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from flint import arb, ctx

from . import fragment_flight as flight
from . import triple_packet as packet

OUT = Path(__file__).with_suffix(".json")
CUT, NEAR, FAR = 168, 26, 48
LINK, SUM = 120, 25
SLOPES = (5, -27, 9, -15)
RADIUS = 145


def watch(x, y, z, k):
    """Centred coordinates. The active link k,k+1 serves the middle rank."""
    assert x < y < z and k <= y <= k + 1
    return (k >= LINK and x + y + z > SUM) or (k + 1 <= -LINK and x + y + z < -SUM)


def tails(b, times):
    v, err = packet.mode(b, RADIUS, 221, times)
    assert err < arb("2e-22")
    for d in range(1, 2 * RADIUS + 1):
        assert abs(2 * (arb(7) * d * b / 216).sin()) > arb(".014")
    values = []
    for length in (NEAR, FAR):
        mass = sum(abs(z) for i, z in enumerate(v) if abs(i - RADIUS) >= length)
        values.append(int((mass * 10**12).upper().ceil().unique_fmpz()))
    return values


def margins():
    # For a touching pair at k, spectator z at zero signed excursion
    # is a fixed multiple of k. List only directions allowed by ordering.
    weights = {"C": [1, 1], "L": [Fraction(3, 2), Fraction(17, 8)]}
    result = {}
    for word, side, ratio in (
        ("LC", "left", Fraction(16, 9)),
        ("CC", "left", Fraction(8, 15)),
        ("LC", "right", Fraction(12, 5)),
        ("CC", "right", Fraction(20, 27)),
    ):
        # side names the close pair, not the detached charge.
        negative = int((side == "left") != (ratio > 1))
        outside = "L" if word == "CC" else "C"
        pair = max(weights[c][negative] for c in word)
        result[side + "_" + word] = str(ratio * weights[outside][negative] - pair)
    return result


def second_price():
    """B2 excess above launch, without reading the preceding A alternatives."""
    with ctx.workdps(50):
        k = 27 * arb.pi()

        def halfgap(d):
            return (k**2 + (arb(d) / 2) ** 2).sqrt()

        hop = (k * (halfgap(32) / 108).sin() / halfgap(32)) ** 2
        over = hop * (1 - 27 / (2 * halfgap(27))) / 2
        assert k + 16 + halfgap(32) < 4 * k
        assert 2 * k - 14.5 + halfgap(-5) + halfgap(-24) < 326
        assert 32 + 13.5 + k + halfgap(27) < 217
        assert 32 + 13.5 + 3 * k - halfgap(27) < 326
        assert 32 + 13.5 + 3 * k + halfgap(27) > 385
        assert 326 + 13 < 4 * k < 385 - 13
        return [0, int((over * 10**9).floor().unique_fmpz())]


def prices(times):
    """RMS change across all 98 active prices and the sharp G reference."""
    pos, rungs, phase, layers = flight.prepare(196, 244, times)
    start = np.flatnonzero((pos == flight.START).all(axis=1))[1]
    assert rungs[start] == 4
    delta = (rungs - 4)[:, None]
    v = np.zeros((len(pos), 4), complex)
    v[start, [0, 3]] = 1  # one even and one odd CLC column
    squares = []
    for t in range(98):
        layer = layers[t % 7]
        odd, blocks, boundary = layer
        assert all(not np.any(v[rows]) for rows in boundary)
        x = v[:, ::3]
        y = delta * x
        y[odd, 1] += (54 * np.pi) * x[odd, 1]
        for u, w, *_ in blocks:
            exchange = (27 * np.pi) * (x[u] - x[w])
            y[u] += exchange
            y[w] -= exchange
        squares.append(np.sum(abs(y) ** 2, axis=0))
        flight.visit(v, phase, layer)
    assert np.max(abs(np.sum(abs(x) ** 2, axis=0) - 1)) < 1e-11
    return {
        "B2_over_pi_lower_billionths": second_price(),
        "rms_98_rungs": np.round(np.sqrt(np.mean(squares, axis=0)), 5).tolist(),
        "max_G_rms_rungs": np.round(np.sqrt(np.max(squares[6::7], axis=0)), 5).tolist(),
        "G98_over_one": np.round(
            np.sum(abs(x[abs(rungs - 4) > 108]) ** 2, axis=0), 7
        ).tolist(),
    }


def receipt():
    holders, times, manifest = packet.work_order.chart()
    assert CUT - LINK >= FAR and 2 * LINK + 1 - SUM - CUT >= FAR
    assert min(221 - 4, 449 - 221) - CUT >= FAR
    with ctx.workdps(280):
        tab = {str(b): tails(b, times) for b in SLOPES}
    near, far = (max(t) for t in zip(*tab.values(), strict=True))
    assert near <= 300_000_000 and far <= 50_000
    assert all(Fraction(q) > 0 for q in margins().values())
    return {
        "manifest": manifest,
        "holders": {
            str(j): holders[j] for j in [27, 28, 101, 219, 220, 221, 222, 341, 414, 415]
        },
        "tail_offsets": [NEAR, FAR],
        "upper_trillionths": tab,
        "electric_margins": margins(),
        "CLC_even_odd": prices(times),
        "sufficient": {
            "terminal_distance": CUT + NEAR,
            "earlier_minimum_absolute_link_end": LINK,
            "earlier_signed_sum_minimum": SUM + 1,
            "error_per_write_billionths": 1000,
            "fixed_error_millionths": 2000,
        },
    }


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
