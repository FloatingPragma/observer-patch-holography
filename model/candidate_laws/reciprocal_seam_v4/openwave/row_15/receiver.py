"""How much distinct work can a separate receiver accept without a mark?"""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..row_13 import escape as e, work

STOPS = (12, 20, 52, 64)
PAIRS = ((0, 3), (1, 4), (2, 5))
ODD_ERROR = 0.0001
PRICE_ERROR = 0.001


def lower(mean_difference, odd, eps, price_error):
    """Width and single-output RMS lower bounds from frequencies alone."""
    if eps < 0 or price_error < 0 or len(odd) != 3:
        raise ValueError("Require three odd probabilities and nonnegative errors")
    lo = [max(0, p - eps) for p in odd]
    hi = [min(0.5, p + eps) for p in odd]
    if any(a > b for a, b in zip(lo, hi, strict=True)):
        raise ValueError("Inconsistent copy comparison")
    visibility2 = max(0.0, 2 * lo[2] - hi[0] - hi[1])
    gap = max(0.0, abs(mean_difference) - 4 * price_error)
    if gap and visibility2 >= 1:
        return dict(price_gap=gap, visibility2=1.0, excluded=True)
    d = float(np.sqrt(1 - visibility2))
    width = gap / d if d else 0.0
    return dict(
        price_gap=gap,
        visibility2=visibility2,
        excluded=False,
        width=width,
        rms=width * float(np.sqrt(visibility2)) / 2,
    )


def copy_odd(a, b):
    # A column array lists possibly unnormalized branches. Indices on
    # inaccessible branches of two independent copies are never swapped.
    overlap = a.conj().T @ b
    return float((1 - np.vdot(overlap, overlap).real) / 2)


def ports(a, b, overlap):
    # The receiver ends in r0 or r1, whose overlap is the supplied real number.
    if not 0 <= overlap <= 1:
        raise ValueError("Bad overlap")
    plus, minus = [
        np.column_stack((a + z * overlap * b, z * np.sqrt(1 - overlap**2) * b))
        / np.sqrt(2)
        for z in (1, -1)
    ]
    return [copy_odd(plus, plus), copy_odd(minus, minus), copy_odd(plus, minus)]


def compare(w, v, swaps):
    occupation = np.sum(abs(v) ** 2, axis=1)
    cuts = np.cumsum(np.array([0, 1, 1, 1, 0, -3])[w], axis=1)
    square = ((cuts[:, :-1] ** 2).T @ occupation).T
    mid = ((cuts[:, 8] - cuts[:, 2]) @ occupation) / 3
    odd = []
    for k in (8, 4, 0):
        diff = v - work.swap(w, v, k, swaps)
        odd.append(np.sum(abs(diff) ** 2, axis=(0, 1)) / 4)
    odd = np.column_stack(odd)
    price = square.sum(1) / 108 + np.pi / 2 * odd.sum(1)
    return dict(
        squares=square.tolist(),
        odd=odd.tolist(),
        price=price.tolist(),
        charge=mid.tolist(),
    )


def read(mounted=False):
    source = Path(work.__file__).with_suffix(".json").read_bytes()
    reference = json.loads(source)
    chart = e.m.route(12, mounted)
    assert all(reference[k] == v for k, v in chart.items())
    assert reference["manifest"] == e.m.source(mounted)[0]["manifest_sha256"]
    data, spaces, ids = e.m.sector(12)
    launch = e.setup(data, spaces, ids)[0]
    swaps = e.projection()[0]
    initial = compare(data[0], launch, swaps)
    results = []
    for t, w, v, *_ in e.stops(mounted, "release", STOPS):
        final = compare(w, v, swaps)
        net = np.subtract(initial["price"], final["price"])
        if t in (12, 20):
            prior = next(q for q in reference["stops"] if q["count"] == t)
            np.testing.assert_allclose(
                net, prior["net_loss"]["means"][:6], atol=2e-12, rtol=0
            )
        if t in (52, 64):
            assert max(final["charge"][:3]) < 0.15 < min(final["charge"][3:])
        flat = v.reshape(-1, 6)
        pairs = []
        for i, j in PAIRS:
            ideal = ports(flat[:, i], flat[:, j], 1.0)
            np.testing.assert_allclose(ideal, [0, 0, 0.5], atol=1e-12, rtol=0)
            marked = ports(flat[:, i], flat[:, j], 0.0)
            np.testing.assert_allclose(marked, [0.25, 0.25, 0.25], atol=1e-12, rtol=0)
            gap = float(net[i] - net[j])
            pairs.append(
                dict(
                    pair=[i, j],
                    gap=gap,
                    ports=ideal,
                    marked=marked,
                    bound=lower(gap, [0.0, 0.0, 0.5], ODD_ERROR, PRICE_ERROR),
                )
            )
        results.append(dict(count=t, final=final, net_loss=net.tolist(), pairs=pairs))
    return dict(
        manifest=reference["manifest"],
        **chart,
        work_sha256=sha256(source).hexdigest(),
        initial=initial,
        odd_error=ODD_ERROR,
        price_error=PRICE_ERROR,
        records=results,
    )


if __name__ == "__main__":
    e.cli(read, __file__)
