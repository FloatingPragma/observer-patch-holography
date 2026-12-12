"""Predict bounded interaction records when detector choice follows release."""

from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from ..private_transfer import study as transfer

HERE = Path(__file__).parent
FILE = HERE / "result.json"
UNIT = 10**12
# Delivery probability loss and further absolute per-rate errors.
BUDGETS = ((6.0e-11, 0.0), (6.0e-11, 1.0e-4), (1.0e-6, 1.0e-4))
LEAK = 1.0e-13
STEP = 2 * 10**16
ANCHOR = 12


def pp(x):
    return np.rint(np.asarray(x) * UNIT).astype(np.int64).tolist()


def words(a, b):
    return np.array([[a * 0, a, b * s, a + s * b] for s in (1, -1)])


def vacuum(power):
    # Probability of an empty output, conditional on the two movement bits.
    return np.concatenate((np.ones((2, 4, 1)), power), axis=-1) * np.exp(
        -power.sum(axis=2, keepdims=True)
    )


def mixed(records):
    ratio = records[:, :, 1:] / records[:, :, :1]
    return (ratio[0] - ratio[1]).mean(axis=0)


def bounds(rates, C, eps, extra):
    # Fidelity angle applied to this binary work test.
    u = np.arcsin(np.sqrt(np.maximum(0, rates - 4 / UNIT)))
    v = np.arcsin(np.sqrt(np.minimum(1, rates + 4 / UNIT)))
    radius = np.arcsin(np.sqrt(eps))
    lower = np.maximum(0, np.sin(np.maximum(0, u - radius)) ** 2 - extra)
    upper = np.minimum(1, np.sin(np.minimum(np.pi / 2, v + radius)) ** 2 + extra)
    assert lower[:, :, :1].min() > 0.88
    left = lower[:, :, 1:] / upper[:, :, :1]
    right = upper[:, :, 1:] / lower[:, :, :1]
    numerators = [(left[0] - right[1]).mean(axis=0), (right[0] - left[1]).mean(axis=0)]
    endpoints = np.array(
        [x / z for x in numerators for z in (C - 4 / UNIT, C + 4 / UNIT)]
    )
    return endpoints.min(axis=0) - 1e-8, endpoints.max(axis=0) + 1e-8


def second(p, e, delta):
    # Conditional power p[s,h,j]. Stationary and radiation together.
    bills = delta + p @ e
    zero = (bills**2 + p @ (e**2)).mean(axis=1)
    return np.column_stack((zero, zero[:, None] + 2 * p.mean(axis=1) * e**2))


def gain(data, e, C):
    excess = (data[:, 1:] - data[:, :1]) / e**2
    return (excess[0] - excess[1]) / (2 * C)


def noisy_second(p, e, ordinary, coeff):
    # Additional conditional variance coeff_j e_j² n_j(n_j-1)(n_j-2).
    # Vacuum incidence gives p³. One quantum adds 9p² on its line.
    baseline = np.mean((p**3) @ (coeff * e**2), axis=1)
    extra = 9 * (p**2).mean(axis=1) * coeff * e**2
    return ordinary + np.column_stack((baseline, baseline[:, None] + extra))


def run(mounted=False):
    src = transfer.receiver.local.src
    t, c, A, _, _, archive = src.chart(1, mounted)
    inputs = {
        "private": transfer.FILE,
        "pair": transfer.charges.FILE,
        "active": HERE.parent / "dynamic_scale/result.json",
    }
    old, pair, active = [json.loads(path.read_text()) for path in inputs.values()]
    for item in (old, pair, active):
        assert (
            item["manifest_sha256"] == src.PINS[0] and item["archive_sha256"] == archive
        )
    assert old["prior_sha256"] == src.digest(inputs["pair"])
    assert old["score_ceiling"] / old["unit"] == BUDGETS[0][0]
    f = transfer.receiver.local.Field(c.toarray(), A, t.seams, 1)
    sources = [t.seams.index(tuple(x)) for x in old["contacts"]]
    r = t.seams.index(tuple(old["receiver"]))
    age = pair["age"]
    assert old["rows"][3]["age"] == age and old["rows"][3]["largest"] == 0
    # Calibrate powers from the local sharp standards only.
    _, _, _, (a, b) = transfer.detector(f, sources, r)
    C = (a.conj() * b).real
    forecast = vacuum(abs(words(a, b)) ** 2)
    # Actual services on new copies, followed by the common waiting interval.
    impulses = (3 * f.write[:, sources].T) * f.phase**age
    p = abs(words(*impulses)) ** 2
    e = 2 * f.nu
    price = float(Fraction(pair["pair"]["static_cross"]))
    delta = np.outer([1, -1], [0, -price / 2, -price / 2, 0])
    assert abs(delta).max() < 0.001 and min(e) > 2.14
    assert min(p[:, 3, :].flat) > 0 and min(abs(C)) > 5.0e-6
    onset = Fraction(active["cases"][0]["work"][0])
    costs = [Fraction(c["stationary"]) for c in pair["cases"]]
    assert float(onset) < min(costs) <= max(costs) < e[0]
    data = vacuum(p)
    assert np.max(abs(data - forecast)) < 2.0e-12
    assert np.max(abs(mixed(np.array(pp(data)) / UNIT) / C - 1)) < 1.0e-6
    ordinary = second(p, e, delta)
    for i, name in enumerate(["forward", "reverse"]):
        assert (
            max(abs(np.array(pp(ordinary[i])) - pair["pair"]["native"][name]["second"]))
            <= 3
        )
    # Counterfactual actuator on the SAME spectra. Half the extra strength
    # is reached at independently priced line 13, deliberately supplied.
    target = 1 + e**2 / (e**2 + e[ANCHOR] ** 2)
    scaled = vacuum(p * target)
    assert max(abs(mixed(scaled) / C - target)) < 1.0e-8
    coeff = (target - 1) / (9 * (abs(a) ** 2 + abs(b) ** 2))
    lotteries = coeff / (LEAK * STEP)
    assert 0 < min(lotteries) < max(lotteries) < 1
    burst = noisy_second(p, e, ordinary, coeff)
    assert max(abs(gain(burst, e, C) - target)) < 1.0e-8
    assert max(abs(gain(ordinary, e, C) - 1)) < 1.0e-8
    budgets = []
    for eps, extra in BUDGETS:
        lo, hi = bounds(forecast, C, eps, extra)
        assert min(hi) >= 1 >= max(lo)
        budgets.append(
            dict(
                failure=pp(eps),
                rate_error=pp(extra),
                low=pp(lo),
                high=pp(hi),
                exclude=[int(z + 1) for z in np.flatnonzero(hi < target)],
            )
        )
    assert len(budgets[0]["exclude"]) == 26
    return dict(
        release=src.native.RELEASE,
        manifest_sha256=src.PINS[0],
        archive_sha256=archive,
        source_sha256={k: src.digest(path) for k, path in inputs.items()},
        seed=2026120113,
        unit=UNIT,
        age=age,
        contacts=old["contacts"],
        receiver=old["receiver"],
        cut=1,
        active=str(onset),
        work=pp(e),
        anchor=ANCHOR + 1,
        reference=pp(C),
        # Store only distinct rows. 00 is (1,0,...,0).
        rows=["10", "01", "11+", "11-"],
        empty=[pp(data[i, h]) for i, h in [(0, 1), (0, 2), (0, 3), (1, 3)]],
        forecast=[pp(z) for z in forecast[:, 3]],
        gains=pp(mixed(data) / C),
        target=pp(target),
        planted=pp(mixed(scaled) / C),
        planted_work=pp(gain(second(p * target, e, delta), e, C)),
        burst_second=pp(burst),
        burst_gain=pp(gain(burst, e, C)),
        leak_denominator=10**13,
        step=str(STEP),
        lottery=pp(lotteries),
        budgets=budgets,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    assert json.loads(FILE.read_text()) == out
    for b in out["budgets"]:
        print(b["failure"], b["rate_error"], b["exclude"])
