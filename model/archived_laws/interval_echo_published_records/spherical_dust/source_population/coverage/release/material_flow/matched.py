"""Match two tracer apertures using ordinary launch counts and interrogate fresh stocks."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
import math

import numpy as np
from scipy.special import jv

from . import measure
from .. import transport

TARGETS = tuple(map(Q, ("3/4", "1", "5/4", "3/2", "7/4", "15/8", "31/16")))
OFFSET = Q(1, 32768)
TICKS = 65536
SHOTS = 2**48


def advance(h, initial, dt):
    """A complex Chebyshev step; the removed common phase leaves each record invariant."""
    if not dt:
        return initial
    radius, centre = 38, -26
    z = radius * abs(dt)
    order = max(1, math.ceil(z))
    while True:
        log_bound = (order + 1) * math.log(z / 2) - math.lgamma(order + 2)
        if log_bound + math.log(2 / (1 - z / (2 * (order + 2)))) < math.log(1e-16):
            break
        order += 1
    coeff = (
        (2 - (np.arange(order + 1) == 0))
        * (-1j) ** (np.arange(order + 1) % 4)
        * jv(np.arange(order + 1), radius * dt)
    )
    old = initial
    cur = (h @ initial - centre * initial) / radius
    out = coeff[0] * old + coeff[1] * cur
    for k in range(2, order + 1):
        new = (2 / radius) * (h @ cur - centre * cur) - old
        out += coeff[k] * new
        old, cur = cur, new
    return out


def select(source, cap):
    weights = measure.preparations()["reversed/sparse"]
    pilot = {}
    for stamp, rows in source["panels"]["80/8"]["samples"].items():
        w = []
        for label in measure.WORDS:
            table = rows[label]["selected_double"]
            w.append(
                2
                * sum(sum(sum(x) for x in a) for a in table[: cap + 1])
                / source["shots"]
            )
        pilot[int(stamp)] = float(weights @ w)
    order = sorted(pilot)

    def bracket(target):
        for lo, hi in zip(order, order[1:]):
            if pilot[lo] > target > pilot[hi]:
                return (lo, hi)
        return None

    return pilot, bracket


def run():
    path = measure.HERE / "records.json"
    source = json.loads(path.read_bytes())
    pilots = [select(source, c) for c in (0, 1)]
    weights = measure.preparations()
    target_list = {}
    skipped = []
    for q in TARGETS:
        lots = {
            (cap, d): pilots[cap][1](q + d) for cap in (0, 1) for d in (-OFFSET, OFFSET)
        }
        if any(v is None for v in lots.values()):
            skipped.append(str(q))
        else:
            target_list[q] = lots
    mid = {Q(lo + hi, 2) for lot in target_list.values() for lo, hi in lot.values()}
    car = transport.federation(1)
    sec = transport.PairSector(car)
    _, _, initial = transport.launch(car, sec)
    dist = transport.owner_distances(car)
    addr = measure.addresses(car, sec, dist)
    h = sec.hamiltonian(32)
    anchor, _, _ = transport.propagate(h, initial, 8, 6, tuple(map(float, sorted(mid))))
    s = dist[np.arange(car.n) // 12]
    masks = [((s[sec.aa] <= c).astype(float) + (s[sec.bb] <= c)) / 2 for c in (0, 1)]
    rng = np.random.default_rng(19081137)
    held = {}
    for q, lot in target_list.items():
        for (cap, d), (left_start, r) in lot.items():
            m = Q(left_start + r, 2)
            left, right = left_start * TICKS, r * TICKS
            fleft, fright = pilots[cap][0][left_start], pilots[cap][0][r]
            target = float(q + d)
            at = int(m * TICKS)
            state = anchor[float(m)]
            log = []
            for _ in range(20):
                tick = max(
                    left + 1,
                    min(
                        right - 1,
                        round(
                            left + (right - left) * (fleft - target) / (fleft - fright)
                        ),
                    ),
                )
                nearby = abs(tick - at) <= abs(tick - int(m * TICKS))
                base, psi = (
                    (at, state) if nearby else (int(m * TICKS), anchor[float(m)])
                )
                state = advance(h, psi, (tick - base) / TICKS)
                at = tick
                fractions = masks[cap] @ (abs(state) ** 2)
                counts = rng.binomial(SHOTS, np.clip(fractions, 0, 1))
                read = float(2 * weights["reversed/sparse"] @ counts / SHOTS)
                log.append([tick, counts.tolist()])
                if abs(read - target) < 9e-7 or right - left <= 2:
                    break
                if read > target:
                    left, fleft = tick, read
                else:
                    right, fright = tick, read
            assert abs(read - target) < 6e-6, (q, cap, d, read - target)
            np.testing.assert_allclose(
                state.conj().T @ state, np.eye(4), atol=2e-11, rtol=0
            )
            _, table = measure.responses(car, sec, state, 8, dist, addr)
            fresh = np.random.default_rng(19081181 + len(held))
            held[f"{q}/{cap}/{int(d > 0)}"] = dict(
                target=str(q),
                offset=str(d),
                cut=cap,
                coarse_bracket=[left_start, r],
                calibration=log,
                tick=at,
                arms={
                    k: measure.instruments(table, fresh, w, SHOTS)
                    for k, w in weights.items()
                },
            )
    return dict(
        input_sha256=sha256(path.read_bytes()).hexdigest(),
        shots=SHOTS,
        time_denominator=TICKS,
        calibration_targets=[str(q) for q in TARGETS],
        unbracketed=skipped,
        measurements=held,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    out = run()
    path = measure.HERE / "matched.json"
    if args.write:
        path.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    else:
        assert json.loads(path.read_bytes()) == out
    for k, v in out["measurements"].items():
        print(k, v["tick"] / TICKS, len(v["calibration"]))
