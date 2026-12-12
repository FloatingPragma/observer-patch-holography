"""Separate undriven spatial meters and driven work. No charged clock fit."""

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..birth_line.contacts import PRICES, collect
from ..birth_line.measure import birth, unitaries

HERE = Path(__file__).parent
ODD = np.array([[1.0, -1.0], [-1.0, 1.0]]) / 2
RATES = (1, 0.5)
PROB = 10**12
WORK = 10**13
CLOCK = 10**24
SPEEDS = (0, 0.5, 1.015, 1.029, 1.15, 1.5)
DOSE = (2000, 4000, 8000)
WAIT = np.array([1])
for _ in range(8):
    WAIT = np.convolve(WAIT, np.ones(16, dtype=np.int64))
assert int(WAIT.sum()) == 16**8 and len(WAIT) == 121
TIMES = np.arange(len(WAIT))
WEIGHTS = WAIT / WAIT.sum()


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def clock(t):
    bright = np.rint(CLOCK * np.sin(np.array(t) / 2) ** 2)
    return bright, 2 * np.arcsin(np.sqrt(bright / CLOCK))


def delayed(h, v):
    # Both private coins remain in the two columns. The wait is a
    # classical mixture, implemented only as a weighted sum of probabilities.
    return unitaries(h, TIMES) @ v


def spatial(h, v):
    """Report only the pooled observations, retaining every address."""
    arms = delayed(h, v)
    pos = WEIGHTS @ (abs(arms[:, 1, :]) ** 2).sum(axis=1)
    odd = WEIGHTS @ (abs(ODD @ arms) ** 2).sum(axis=(1, 2))
    # Distinct copies. Compare the same charge before and after the wait.
    switched = WEIGHTS @ (abs(unitaries(h, TIMES)[:, (0, 1), (1, 0)]) ** 2).mean(axis=1)
    # Sharp readings at either end start the speed calibration. Give
    # one or three exchange-only quarter turns, then resume the full
    # undriven generator and count displacements relative to that start.
    _, quarter = clock(np.pi / 2)
    _, delta = clock(1 / 128)
    launch = unitaries(ODD, [quarter, 3 * quarter])
    np.testing.assert_allclose(abs(launch) ** 2, 0.5, atol=1e-13, rtol=0)
    y = unitaries(h, delta) @ launch
    speeds = (abs(y[:, (0, 1), (1, 0)]) ** 2).mean(axis=1)
    return [round(float(z) * PROB) for z in (pos, odd, *speeds, switched)]


def size_bank(terms):
    v = birth(terms["cases"][0]["strict"])
    assert all(np.array_equal(birth(c["strict"]), v) for c in terms["cases"])
    flux = [F(terms["cases"][0]["pre"])] + [
        F(r[0]) for r in terms["preflux_lower_and_three_colours"]
    ]
    assert len(flux) == 141 and min(flux) == F(-33, 68) and max(flux) == F(26, 17)
    sizes = []
    for i, f in enumerate(flux):
        for a in RATES:
            # Exterior terms are identical on both words. The active
            # seam has these two electric readings on every placement.
            h = ODD + np.diag([float(a * e**2 / 18) for e in (f, f - 3)])
            sizes.append([i, a, *spatial(h, v)])
    return dict(
        manifest_sha256=terms["manifest_sha256"],
        plan_sha256=digest(HERE / "DESIGN.md"),
        prior_sha256=digest(PRICES),
        wait_weights=WAIT.tolist(),
        probability_unit=PROB,
        slots=[0, 1],
        clock_unit=CLOCK,
        neutral_bright=[int(clock(t)[0]) for t in (1, np.pi / 2, 1 / 128)],
        columns=[
            "placement",
            "rate",
            "left",
            "odd",
            "quarter",
            "three_quarters",
            "switched",
        ],
        trials=sizes,
        controls=[
            [c["name"], 0 if c["name"] == "original" else flux.index(F(c["pre"]), 1)]
            for c in terms["cases"]
        ],
    )


def confirm_hits(hits, step, s, d):
    """Bound each count against the requested width, including zeroes."""
    with localcontext() as ctx:
        ctx.prec = 50
        h = Decimal(step)
        sh = Decimal(str(s)) * h
        decay = (-sh).exp()
        env = (-sh / 2).exp()
        tail = np.cumsum(WAIT[::-1])[::-1]
        for j, recorded in enumerate(reversed(hits)):
            if s == 0:
                env = Decimal(int(tail[j // int(1 / step) + 1])) / 16**8
            width = h * env / d
            assert width <= Decimal(1) / 32000
            predicted = CLOCK * (width**2 / 4 - width**4 / 48)
            assert abs(recorded - predicted) < Decimal("0.79")
            assert not recorded or predicted > Decimal("0.30")
            env *= decay


def schedules(step):
    u = np.arange(TIMES[-1] - step / 2, 0, -step)
    tail = np.cumsum(WEIGHTS[::-1])[::-1]
    batch = []
    widths = []
    for s in SPEEDS:
        envelope = tail[np.ceil(u).astype(int)] if s == 0 else np.exp(-s * u)
        for d in DOSE:
            planned = step * envelope / d
            hits, t = clock(planned)
            assert max(abs(planned - t)) < 2e-12
            hits = [int(z) for z in hits]
            confirm_hits(hits, step, s, d)
            batch.append([s, d, hits[-1], hits[-1 - int(1 / step)], sum(hits)])
            widths.append(t)
    return batch, np.array(widths)


def terminal(wave):
    p = (abs(wave) ** 2).sum(axis=-1)
    np.testing.assert_allclose(p.sum(axis=-1), 1, atol=2e-11, rtol=0)
    p = p / p.sum(axis=-1, keepdims=True)
    return WEIGHTS @ p


def circuit(case, a, schedules_by_step):
    _, unloaded, cost, loaded, more = np.array(
        [[float(F(x)) for x in row] for row in case["costs"]]
    ).T
    assert np.max(abs(more - cost - 1 / 9)) < 1e-14
    h, pulse = [ODD + np.diag(a * charge) for charge in (unloaded, loaded)]
    init = delayed(h, birth(case["strict"]))
    blank = terminal(unitaries(h, TIMES[-1]) @ init) @ cost
    out = []
    for step, (rows, widths) in schedules_by_step.items():
        wait = unitaries(h, (step - widths) / 2)
        gates = wait @ unitaries(pulse, widths) @ wait
        net = np.broadcast_to(np.eye(2), (len(rows), 2, 2))
        for gate in gates.transpose(1, 0, 2, 3):
            net = gate @ net
        # Marking the address gives the identity mixture at every wait.
        np.testing.assert_allclose(
            (abs(net) ** 2).sum(axis=2) / 2, 0.5, atol=2e-11, rtol=0
        )
        probs = terminal(net[:, None] @ init)
        for p, (s, d, *_) in zip(probs, rows, strict=True):
            work = p @ ((1 - 1 / d) * cost + more / d)
            out.append(
                [step, s, d, round(WORK * float(p @ cost)), round(WORK * float(work))]
            )
    return dict(
        name=case["name"], rate=a, blank=round(WORK * float(blank)), comparisons=out
    )


def check(name, data, write):
    path = HERE / name
    if write:
        with path.open("x") as out:
            out.write(json.dumps(data, separators=(",", ":")) + "\n")
    prior = json.loads(path.read_bytes())
    if name == "work.json":
        for a, b in zip(prior["banks"], data["banks"], strict=True):
            for x, y in zip(a.pop("comparisons"), b.pop("comparisons"), strict=True):
                assert x[:3] == y[:3]
                np.testing.assert_allclose(x[3:], y[3:], atol=12, rtol=0)
    assert prior == data


def collect_all(write):
    terms = collect()
    earlier = json.loads(PRICES.read_bytes())
    assert all(earlier[k] == v for k, v in terms.items())
    check("positions.json", size_bank(terms), write)
    widths = {step: schedules(step) for step in (1 / 16, 1 / 32)}
    check(
        "work.json",
        dict(
            positions_sha256=digest(HERE / "positions.json"),
            work_unit=WORK,
            pulse_counters=[[step, batch] for step, (batch, _) in widths.items()],
            banks=[circuit(c, a, widths) for c in terms["cases"] for a in RATES],
        ),
        write,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    collect_all(parser.parse_args().write)
    print(
        "Verified 282 size banks and 216 pulse comparisons including the static references."
    )
