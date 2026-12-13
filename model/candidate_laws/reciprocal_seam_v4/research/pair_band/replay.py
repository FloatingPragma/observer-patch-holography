"""Predict terminal charge, retention and motion from a paid strict opening."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from ...runner import check
from ....reciprocal_seam import RELEASE
from .meter import comparison, layer, price, single_gate, vector
from .path import PATH, SOURCE, chart, check_funding, dispatch
from .prepare import prepare, execute
from .projection import PREPARATIONS, weight, lower

OUT = Path(__file__).with_name("result.json")
ORIGIN = {"sharp": SOURCE, "seven": SOURCE, "packet": SOURCE - 4, "moving": SOURCE - 22}
STOP = 24


def setup(launch, weights, origin):
    size = max(y for _, y in weights) + 1
    if launch == "seven":
        v = vector({(0, 1): 1}, 5, 0)
        out, cost = execute(v, [(j, None) for j in (1, 2, 2, 2, 1, 0, 3)])
        assert np.allclose(out, vector(weights, 5, 0), rtol=0, atol=1e-14)
    else:
        cost = prepare(weights)
    start = vector({(0, 1): 1}, len(PATH), SOURCE)
    walk = [(j, None) for i in range(SOURCE, origin, -1) for j in (i - 1, i - 1, i, i)]
    v, _ = execute(start, walk)
    assert np.array_equal(v, vector({(0, 1): 1}, len(PATH), origin))
    return dict(width=size, positioning_ties=len(walk), pulse=cost)


def exact_readings(weights, origin):
    # No normalization until after the integer sums. Differences in price()
    # are Gaussian half-integers, with exact binary squares and sums.
    v = np.zeros((len(PATH),) * 2, complex)
    for (a, b), c in weights.items():
        assert c == complex(int(c.real), int(c.imag)) and abs(c) < 2048
        v[a + origin, b + origin] = c
    assert len(weights) <= 256 and 96 * 256 * 2048**2 * 128 < 2**53
    norm = int(np.vdot(v, v).real)
    overlap = np.vdot(v[2:, 2:], v[:-2, :-2]).real
    even, odd = 4 * price(v, origin)
    assert all(w == int(w) for w in (even, odd, overlap))
    return F(int(even + odd), 8 * norm), F(int(overlap), norm)


def read(v):
    p = abs(v) ** 2
    x, y = np.indices(p.shape)
    assert abs(p.sum() - 1) < 1e-12
    assert not p[y <= x].any()
    return dict(
        mean_centre=float((p * (x + y)).sum() / 2),
        both_past_birth=float(p[x > SOURCE + 1].sum()),
        within_four=float(p[y - x <= 4].sum()),
        within_six=float(p[y - x <= 6].sum()),
    )


def replay(launch, order):
    weights = PREPARATIONS[launch]
    origin = ORIGIN[launch]
    assert (
        origin - STOP >= 2
        and origin + max(y for x, y in weights) + STOP < len(PATH) - 2
    )
    circuit = setup(launch, weights, origin)
    v = vector(weights, len(PATH), origin)
    control = v.copy()
    reference = v.copy()
    meters = {k: float(t) for k, t in comparison(v, origin).items()}
    q, z = exact_readings(weights, origin)
    assert (
        abs(float(q) - meters["mean"]) < 1e-12
        and abs(float(z) - meters["shift"]) < 1e-12
    )
    history = []
    for n in range(STOP + 1):
        if n:
            edges = range((origin + n - 1) % 2, len(PATH) - 1, 2)
            v = layer(v, edges)
            control = layer(control, edges, free=True)
        if n % 2 == 0:
            actual = comparison(v, origin)
            assert all(abs(t - actual[k]) < 5e-13 for k, t in meters.items())
        now = read(v)
        assert now["within_four"] >= lower(launch, 2) and now["within_six"] >= lower(
            launch, 3
        )
        if n in (0, 4, 12, 24):
            history.append(dict(visits=n, original=now, free_phase=read(control)))
    for _, _, j, _ in dispatch(order, STOP):
        reference = single_gate(reference, j)
    assert np.max(abs(reference - v)) < 5e-14
    return dict(
        origin=origin,
        preparation=circuit,
        band_weight=str(weight(launch)),
        band_probability=float(weight(launch)),
        uniform={
            str(2 * m): dict(
                far_norm_squared=str(weight(launch, m)), near_floor=lower(launch, m)
            )
            for m in (2, 3, 4)
        },
        sign_and_translation=dict(**meters, exact_mean=str(q), exact_shift=str(z)),
        records=history,
    )


def run(mounted=False):
    source = chart(mounted)
    return dict(
        release=RELEASE,
        source=source,
        settings_checked=check_funding(),
        source_index=SOURCE,
        simulated=True,
        launches={k: replay(k, source["priority"]) for k in PREPARATIONS},
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    actual = run(args.mounted)
    if args.write:
        OUT.write_text(json.dumps(actual, indent=2, sort_keys=True) + "\n")
    check(actual, json.loads(OUT.read_text()))
    for k, r in actual["launches"].items():
        print(
            k,
            r["band_probability"],
            r["uniform"]["6"]["near_floor"],
            r["sign_and_translation"],
        )


if __name__ == "__main__":
    main()
