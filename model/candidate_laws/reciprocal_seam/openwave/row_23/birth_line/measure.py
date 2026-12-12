"""Clock, address and independent B work on copies of a strict birth."""

import argparse
from fractions import Fraction as F
from math import acos, pi
import json

import numpy as np

from ..mobile_response.drive import CLOCK, timer
from .contacts import PRICES, collect

UNIT = 10**13
SPEEDS = (0.5, 1.004, 1.015, 1.08, 1.5)
LENGTH = 32


def record(a):
    return np.rint(np.asarray(a) * UNIT).astype(np.int64).tolist()


def unitaries(generator, durations):
    e, v = np.linalg.eigh(generator)
    return (v * np.exp(-1j * np.asarray(durations)[..., None, None] * e)) @ v.T


def birth(terms):
    # Keep both private outcomes. Each column represents one collar coin.
    v = np.zeros((2, 2), complex)
    for left, (coin, orientation), amplitude in terms:
        assert orientation == -2
        v[left - 4, coin] += float(F(amplitude))
    assert np.linalg.norm(v) == 1
    return v


def experiment(case, rate, schedules):
    _, base, price, driven, direct = np.array(
        [[float(F(x)) for x in row] for row in case["costs"]]
    ).T
    odd = np.array([[1, -1], [-1, 1]]) / 2
    h, on = [odd + np.diag(rate * x) for x in (base, driven)]
    v = birth(case["strict"])
    # Condition only the calibration copies on which stock was seen.
    # The switch probability is averaged over BOTH initial addresses.
    weights = (abs(v) ** 2).sum(axis=1)
    clocks = [timer(t) for t in (1, 2, 3)]
    switches, left = [], []
    for _, t in clocks:
        U = unitaries(h, t)
        switches.append(np.diag((abs(U) ** 2)[::-1]) @ weights)
        left.append((abs(U @ v) ** 2).sum(axis=1)[1])
    ticks = record(switches)
    gap = acos(ticks[1] / (2 * ticks[0]) - 1)
    half_count, half = timer(pi / (2 * gap))
    launch = unitaries(h, [0, 2 * half]) @ v
    idle = unitaries(h, LENGTH) @ launch
    blank = (abs(idle) ** 2).sum(axis=2) @ price
    rows = []
    for step, batch in schedules:
        width = np.array([row[-1] for row in batch])
        free = unitaries(h, (step - width) / 2)
        pulse = unitaries(on, width)
        gates = free @ pulse @ free
        net = np.broadcast_to(np.eye(2), (len(batch), 2, 2))
        for gate in gates.transpose(1, 0, 2, 3):
            net = gate @ net
        final = net[:, None] @ launch
        p = (abs(final) ** 2).sum(axis=3)
        np.testing.assert_allclose(p.sum(axis=2), 1, atol=1e-10, rtol=0)
        p = p / p.sum(axis=2)[:, :, None]
        # A permanent which-end mark gives the two initial basis
        # populations, with every subsequent intervention retained.
        marked = abs(net[:, None] @ unitaries(h, [0, 2 * half])) ** 2 @ weights
        np.testing.assert_allclose(marked, 0.5, atol=1e-10, rtol=0)
        for (s, d, _), probs in zip(batch, p, strict=True):
            total = probs @ ((1 - 1 / d) * price + direct / d)
            rows.append([step, s, d, record(probs @ price), record(total)])
    return dict(
        case=case["name"],
        rate=rate,
        calibration_hits=[h for h, _ in clocks],
        switch=ticks,
        lower_on_left=record(left),
        half_wait_twice=half_count,
        blank=record(blank),
        mobile_and_total=rows,
    )


def measure():
    bank = collect()
    counts, timing = [], []
    for step in (1 / 16, 1 / 32):
        t = np.arange(LENGTH - step / 2, 0, -step)
        batch = []
        for s in SPEEDS:
            for d in (2000, 4000):
                pulses = [timer(z) for z in np.exp(-s * t) * step / d]
                counts.append([step, s, d, [p[0] for p in pulses]])
                batch.append((s, d, [p[1] for p in pulses]))
        timing.append((step, batch))
    return bank | dict(
        clock_divisions=CLOCK,
        work_divisions=UNIT,
        clocks=counts,
        banks=[
            experiment(case, rate, timing)
            for case in bank["cases"]
            for rate in (1, 0.5)
        ],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    bank = measure()
    if args.write:
        with PRICES.open("x") as out:
            out.write(json.dumps(bank, separators=(",", ":")) + "\n")
    stored = json.loads(PRICES.read_bytes())
    for a, b in zip(stored["banks"], bank["banks"], strict=True):
        for r, s in zip(
            a.pop("mobile_and_total"), b.pop("mobile_and_total"), strict=True
        ):
            assert r[:3] == s[:3]
            np.testing.assert_allclose(r[3:], s[3:], atol=10, rtol=0)
    assert stored == bank
    print(
        "Verified reversible contacts, clocks, 6 launch banks and 240 terminal comparisons."
    )
