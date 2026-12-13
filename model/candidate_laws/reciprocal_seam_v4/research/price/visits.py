"""Price per active visit versus price on every continuing clock record."""

import json
from math import asin, sqrt

import numpy as np
from scipy.linalg import expm

from ..release.study import source
from ...dynamics import WORK_PER_PHASE


def signs(upper, lower, *, local=True, extra=0.0):
    """The price acts only during the matched contact in the local variant."""
    s, launches = source()
    v = launches[:, 0]
    amounts = {0: 0.0, 4: upper, 5: lower}
    for k, layer in enumerate(s.layers):
        active = {s.owners.index(h) for h in s.edges[layer[0]]}
        paid = active if local else range(len(s.owners))
        costs = np.array([sum(amounts[w[j]] for j in paid) for w in s.words])
        # The extra phase is a control paid by the contact, separate from stock.
        if k == 1:
            costs += np.array(
                [extra if any(w[j] == 5 for j in active) else 0.0 for w in s.words]
            )
        if not np.array_equal(costs[s.swaps[layer[0]]], costs):
            raise ValueError("A visit must charge the same two stocks before and after")
        v = expm(-1j * (s._generator(layer) + np.diag(costs / WORK_PER_PHASE))) @ v
    # Compare both orientations for either location of the vacancy. At this
    # count holder 12 is always occupied. Every trial enters both sign banks.
    z = 0j
    for i, w in enumerate(s.words):
        if w[1] == 5:
            j = s.words.index(tuple(9 - y if y else 0 for y in w))
            z += 2 * np.conj(v[i]) * v[j]
    return complex(z)


def infer(z, ref):
    return float(-WORK_PER_PHASE * np.angle(z / ref))


def report():
    ref = signs(0, 0)
    outcomes = []
    for u, low in ((0, 0), (1 / 6, -1 / 6), (0, 1 / 18)):
        local = signs(u, low)
        common = signs(u, low, local=False)
        outcomes.append(
            dict(
                upper=u,
                lower=low,
                local=[local.real, local.imag],
                uniform=[common.real, common.imag],
                inferred=infer(local, ref),
            )
        )
    # Exact centre of a proposed measurement, independent error bound per
    # quadrature in both measured and calibrated reference signs.
    eps = 0.001
    radius = 2 * WORK_PER_PHASE * asin(sqrt(2) * eps / abs(ref))
    return dict(comparisons=outcomes, error_per_sign=eps, price_radius=radius)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
