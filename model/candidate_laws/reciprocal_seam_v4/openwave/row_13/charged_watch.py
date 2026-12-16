"""Earlier contact requirements for the first nonzero charge on the full guide."""

from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np

from . import triple_packet as packet

OUT = Path(__file__).with_suffix(".json")
RADIUS = 210
STRIPS = ((17, 158), (159, 300), (301, 442))
HORIZON = 3000
PILOT = 840
LOSS = Q(3, 10**10)


def enclosures(slots):
    # Residual, minimum phase chord and discarded one-rank column tails.
    defect, gap = arb("1e-27"), arb(".003")
    tail = arb("1e-11")
    bounds = {}
    for entry in (0, -3):
        for q in (1, -3):
            b = entry**2 - (entry + q) ** 2
            v, error = packet.mode(b, RADIUS, 221, slots)
            assert error < defect
            for d in range(1, 2 * RADIUS + 1):
                assert abs(2 * (arb(7) * d * b / 216).sin()) > gap
            mass = sum(abs(z) for i, z in enumerate(v) if abs(i - RADIUS) >= 70)
            assert mass < tail
            bounds[str(b)] = int((mass * 10**14).ceil().unique_fmpz())

    h2 = 1 + arb("1e-18")
    assert 1 + 4 * RADIUS * 2 * defect / gap < h2
    transport = 2 * (2 * RADIUS + 3) * defect
    end = tail + (4 * RADIUS + 1) * (h2 - 1)
    assert end < arb("1.1e-11")
    # Clip at both sides twice, then allow for the non-meeting compression.
    assert 16 * end + transport < arb(LOSS.numerator) / LOSS.denominator
    return bounds


def left_edge(slots, start, n):
    for t in range(n):
        if start and slots[start - 1] == t % 7:
            start -= 1
    return start


def neutral(slots):
    """Exact Gaussian integers, denominator 2 per write, including on waits."""
    x = [(0, 0)] * 456
    x[158] = (1, 0)
    layers = [np.flatnonzero(slots == t).tolist() for t in range(7)]
    for t in range(PILOT):
        y = [(2 * a, 2 * b) for a, b in x]
        for j in layers[t % 7]:
            (a, b), (c, d) = x[j : j + 2]
            y[j] = (a + c + b - d, b + d - a + c)
            y[j + 1] = (a + c - b + d, b + d + a - c)
        x = y
    assert sum(a * a + b * b for a, b in x) == 4**PILOT
    return Q(sum(a * a + b * b for a, b in x[:17]), 4**PILOT)


def charged_front(holders, slots, manifest):
    """Uniform over each two-dimensional untagged launch subspace."""
    data = json.loads(OUT.with_name("open_tail.json").read_bytes())
    assert manifest == data["manifest"] and list(holders[-12:]) == data["holders"]
    assert slots[445] < slots[446]
    edge = {"N": 70, "P": 78}
    for side, floor in edge.items():
        a, b, x, y = [
            Q(2 * z - 4 * u, data["unit"])
            for z, u in zip(
                data[side]["opening_odd"], data[side]["free_gap_five"], strict=True
            )
        ]
        # Initial nonzero charge effect, using both quadratures of the low pair.
        centre = (a + b) / 2
        error = 6 * Q(20, 10**6)
        assert min(a, b) - abs(x - centre) - abs(y - centre) - 5 * error > Q(floor, 100)
    hop = Q(497, 1000)
    g = arb.pi() / 4
    for b in (-1, -9, 5, -27):
        omega = (g**2 + (arb(b) / 216) ** 2).sqrt()
        assert (g * omega.sin() / omega) ** 2 > arb(497) / 1000
    first = [0]
    for j in range(445, 15, -1):
        first.append(first[-1] + 1 + (int(slots[j]) - first[-1]) % 7)
    rows = []
    for d, gap, unit in ((6, 3, 12), (7, 4, 12), (430, 35, 135)):
        repeats = (first[d] - first[d - gap]) // 7
        if repeats < 2:
            miss = Q(repeats, 2 ** (d - gap))
        else:
            miss = Q(4, 5) ** (d - gap) * 8 ** (repeats - 1)
        assert miss <= Q(1, 8)
        rows.append(
            dict(
                links=d,
                receiver=holders[446 - d],
                write=first[d],
                vacant=gap,
                miss_ceiling_1e12=-int(-miss * 10**12 // 1),
                scale_power=unit,
                joint_floor={
                    k: int(Q(f, 100) * hop**d * (1 - miss) * 10**unit)
                    for k, f in edge.items()
                },
            )
        )
    return rows


def receipt():
    holders, slots, manifest = packet.work_order.chart()
    with ctx.workdps(380):
        tails = enclosures(slots)
        front = charged_front(holders, slots, manifest)
    rear = left_edge(slots, 448, PILOT)
    assert rear > 158
    target = Q(3, HORIZON) * (Q(1, 2) - (HORIZON + 1) * LOSS)
    return dict(
        manifest=manifest,
        holders={
            str(i): holders[i]
            for i in (0, 16, 17, 158, 159, 300, 301, 442, 445, 446, 448, 455)
        },
        tail_ceiling_1e14=tails,
        charged_front=front,
        strips=[list(pair) for pair in STRIPS],
        terminal_half=dict(
            write=HORIZON,
            earlier_floor_1e12=int(target * 10**12),
            meeting_floor_1e12=int((target / 2) ** 2 * 10**12),
        ),
        control=dict(
            write=PILOT,
            rear_min=rear,
            neutral_floor_1e12=int(neutral(slots) * 10**12),
            charged_ceiling_1e12=int(LOSS * (PILOT + 1) * 10**12),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
