"""Trial records, complete angular failures and comparisons with the frozen predictions."""

import numpy as np

from ..pair_guide import plan, source
from . import exterior, meters, ports, predict, release
from .meters import ERROR, TRIALS


def intersects(a, b):
    return bool(a[0] <= b[1] and b[0] <= a[1])


def order_test(p, expected, rng):
    n = ports.bearings()
    rates = ports.orders(p, predict.START, np.vstack((n, np.eye(3))))
    clicks = rng.multinomial(TRIALS, rates)
    kept = rng.binomial(TRIALS, np.linalg.norm(p, axis=0)**2)
    hand = ports.handed(p, predict.START)
    k = rng.multinomial(TRIALS, [*hand, 1-sum(hand)])
    success = clicks[:, :, :2].sum(axis=-1)/TRIALS
    plus = clicks[:12, :12, 0]/TRIALS
    passed = (abs(plus-expected["order_success"]*expected["order_plus"]) <= ERROR)
    return dict(preparations=kept.tolist(), orders=clicks.tolist(), hand=k.tolist(),
                passed=int(passed.sum()), success=bool(np.all(
                    abs(success-expected["order_success"]) <= ERROR)))


def exchange(p, z, purity, expected, rng):
    """Two independent stocks each occupy one of the 24 near seats, with partners retained."""
    # The unmeasured partner and background can be compressed by an isometry.
    b, s, _ = np.linalg.svd(z, full_matrices=False)
    first = np.kron(b*s, release.channel(p)[:, None])
    rates = []
    for j in range(12):
        second = np.kron(b*s, release.channel(p, j)[:, None])
        x = np.einsum("ia,jb->ijab", first, second)
        # One occupied seat per block. The transposition has one occupied crossing.
        rates.append(np.linalg.norm(x-x.swapaxes(0, 1))**2/4)
    k = rng.binomial(TRIALS, rates)
    lo, hi = [(1-v*expected["overlap"][predict.START])/2 for v in reversed(purity)]
    good = (lo <= k/TRIALS+ERROR) & (hi >= k/TRIALS-ERROR)
    return dict(clicks=k.tolist(), passed=int(good.sum()))


def flight(op, blank, full, row, expected, rng):
    readings = []
    weights = expected["far_weight"]
    for test in row["stops"]:
        probs = release.positions(op, test["count"], blank, full)[:, 2]
        k = rng.binomial(TRIALS, probs)
        delta = 2*(k[1]-k[0])/TRIALS
        lo, hi = test["far"]
        passed = (lo*weights <= delta+4*ERROR) & (hi*weights >= delta-4*ERROR)
        total = (delta.sum()-48*ERROR, delta.sum()+48*ERROR)
        readings.append(dict(count=test["count"], clicks=k.tolist(), resolved=int(passed.sum()),
                             far=total, matched=intersects(total, test["far"])))
    return readings


def run():
    target = predict.forecast()
    expected = predict.ports(ports.bearings())
    rng = np.random.default_rng(predict.SEED)
    probe_rng = np.random.default_rng(predict.PROBE_SEED)
    ref = exterior.reference(probe_rng)
    pair = source.Pair()
    cal = plan.calibrate()
    banks = []
    for side in range(2):
        a, p = ports.prepare(side)
        v = release.channel(p)
        op = release.generator(side)
        held = release.generator(side, held=True)
        angular = order_test(p, expected, rng)
        rows = []
        for trial, sign in zip(target["rows"], target["comparison"], strict=True):
            if trial["side"] != side:
                continue
            if (trial["load"], side) != (sign["load"], sign["side"]):
                raise ValueError("Mismatched exchange calibration")
            blank, z = release.launch(pair, trial["load"], side)
            full = release.load_near(blank, z, v)
            row = dict(load=trial["load"], work=meters.activation(a, v, z, cal, rng),
                       clock=meters.delay(held, z, v, rng),
                       motion=meters.between(release.middle(op, blank, v), cal["gain"], rng),
                       exchange=exchange(p, z, sign["purity"], expected, rng),
                       flight=flight(op, blank, full, trial, expected, rng))
            # Conditional keep probabilities for the near selections in the B comparison.
            basis = np.array([[1., 0.], [0., 1.], [2**-.5, 2**-.5]])
            row["near"] = (np.linalg.norm(basis @ z, axis=1)**2).tolist()
            row["emission"] = float(np.linalg.norm(pair.launch(trial["load"])[1])**2)
            far, = [x["far"] for x in row["flight"] if x["count"] == predict.PROBE_COUNT]
            row["colour"] = exterior.sample(probe_rng, ref["unit"], op, blank, full, side, v, far)
            rows.append(row)
        banks.append(dict(side=side, spatial=angular, rows=rows))
    return dict(target=target, wires=release.wires(), banks=banks, trials=TRIALS,
                seed=predict.SEED, error=ERROR, colour=ref, probe_seed=predict.PROBE_SEED)
