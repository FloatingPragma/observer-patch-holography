"""A local clock times calibrated passage to the first live native activation."""

import argparse
import json
from itertools import product
import math

import numpy as np

import geometry as geo
import native as n
from experiment import EPS, TAIL, interval, weighted_box

RETURNS = 2**42
FIXED = 2**39


def stopped(prob, rng):
    misses = int(rng.negative_binomial(RETURNS, prob))
    chances = RETURNS + misses
    # Native opposite-triplet pure stocks give a fair independent SWAP clock tick.
    ticks = int(rng.binomial(chances, 0.5))
    # T_R <= t iff Bin(t,p) >= R; T_R >= t iff Bin(t-1,p) <= R-1.
    # Invert these two fixed-count Hoeffding tails on the stopping time,
    # without evaluating beta quantiles at trillion-scale integer shapes.
    tail_constant = math.log(2 / TAIL) / 2
    pl = math.nextafter(
        max(0.0, RETURNS / chances - math.sqrt(tail_constant / chances)), -math.inf
    )
    pu = math.nextafter(
        min(
            1.0,
            (RETURNS - 1) / (chances - 1) + math.sqrt(tail_constant / (chances - 1)),
        ),
        math.inf,
    )
    clock = interval(ticks, chances)
    band = np.array([clock[0] / pu, clock[1] / pl])
    assert band[0] < 0.5 / prob < band[1]
    return dict(
        returns=RETURNS, opportunities=chances, ticks=ticks, mean_ticks_99=band.tolist()
    )


def local_survival(t, m):
    total = 0.0
    for w, fr in enumerate(n.FRAMES):
        overlap = (fr[1].T @ fr[7])[n.LABELS[:, 3], n.LABELS[:, 2]]
        active = (1 - overlap**2) / 2
        total += n.KERNEL[w] @ ((1 - active) ** m * n.source.prior(t))
    return float(total)


def run():
    rng = np.random.default_rng(202611297175)
    readings = n.single()
    ref = readings.mean(axis=1)
    dq = readings @ n.designated()
    grad = np.array(
        [geo.derivative(e)[0]["fixed_volume_area_slope"] for e in np.eye(30)]
    )
    raw = []
    boxes = []
    for p, d in zip(ref, dq, strict=True):
        runs = [stopped(p + t * d, rng) for t in (-EPS, 0.0, EPS)]
        tm, tm0, tp = [r["mean_ticks_99"] for r in runs]
        # Lwait=2*T(t)/T0. For an affine p(t), its derivative at zero
        # is -T0*(1/Tplus-1/Tminus)/EPS, using only elapsed-duration intervals.
        values = [-z * (1 / b - 1 / a) / EPS for a, z, b in product(tm, tm0, tp)]
        bounds = [min(values), max(values)]
        assert bounds[0] < -2 * d / p < bounds[1]
        raw.append(runs)
        boxes.append(bounds)
    area = weighted_box(grad, boxes)
    mesh = []
    v0, _ = geo.regional(geo.VERT)
    for t in (-EPS, 0.0, EPS):
        p = geo.embedded(2 / (1 + t * dq / ref))
        volume, outer = geo.regional(p)
        mesh.append(
            dict(
                t=t,
                volume=volume,
                area=outer,
                fixed_volume_area=outer * (v0 / volume) ** (2 / 3),
            )
        )
    survival = []
    for t, m in product((-EPS, 0.0, EPS), (1, 8, 64)):
        k = n.EDGES.index((1, 7))
        fixed = local_survival(t, m)
        fresh = (1 - ref[k] - t * dq[k]) ** m
        hits = [int(rng.binomial(FIXED, x)) for x in (fixed, fresh)]
        survival.append(
            dict(
                t=t,
                opportunities=m,
                unresolved_if_same=fixed,
                unresolved_if_fresh=fresh,
                counts=hits,
                per_arm=FIXED,
                held_99=[interval(z, FIXED).tolist() for z in hits],
            )
        )
    assert area[0] > 0
    return n.source.portable(
        dict(
            seed=202611297175,
            runs=raw,
            edge_derivative_99=boxes,
            predicted_fixed_volume_area_slope=geo.derivative(-2 * dq / ref)[0][
                "fixed_volume_area_slope"
            ],
            timed_fixed_volume_area_slope_99=area,
            closed_shapes=mesh,
            repeat_checks=survival,
        )
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(__doc__)
    cli.add_argument("--write", action="store_true")
    result = run()
    file = n.HERE / "timing.json"
    if cli.parse_args().write:
        file.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    else:
        assert json.loads(file.read_text()) == result
    print(
        "Verified reset-clock regional expansion and the persistent wait on untouched resident pairs."
    )
