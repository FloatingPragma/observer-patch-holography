"""The contact modular phases, in their recorded order, reproduce the v4 sweep."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import live_source as src

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10


def phase_reader(chart):
    """One isolated contact. Read two superpositions on separate launches."""
    a, b = chart["holders"][:2]
    pair = Sector([(a, b)], {a: 1, b: 2}, chart["field"][:1])
    same, changed = pair.evolve(1)
    even = (same + changed) / np.sqrt(2)
    odd = (same - changed) / np.sqrt(2)
    # Plus-X projects onto the prepared word, minus-Y onto (even - i odd)/sqrt(2).
    x, y = abs(same) ** 2, abs((even + 1j * odd) / np.sqrt(2)) ** 2
    return x, y, np.arctan2(2 * y - 1, 2 * x - 1)


def pair_odds(rho, layers):
    odd = src.o.patch.a.ODD
    out = np.empty(4)
    for k, layer in enumerate(layers):
        for i in (k, k + 2):
            pair = src.o.region(rho, i, 2)
            p = np.trace(odd @ pair).real
            expected = (1 - p) / 6 * (np.eye(9) - odd) + p / 3 * odd
            assert np.max(abs(pair - expected)) < 1e-12
            out[i] = p
        rho = layer @ rho @ layer.conj().T
    return out


def odd_operators():
    return [(np.eye(243) - src.o.swaps(3)(i, i + 1)) / 2 for i in range(4)]


def gap(p):
    return np.log((1 - p) / (2 * p))


def layers_from_rates(rates, step):
    ident = np.eye(243)
    ops = odd_operators()
    single = [
        ident + np.expm1(-1j * step * gap(p)) * o
        for p, o in zip(rates, ops, strict=True)
    ]
    return single[0] @ single[2], single[1] @ single[3]


def sign_product(rho, f):
    swap = src.o.swaps(3)(2, 3)
    signed = (swap @ rho + rho @ swap) / 2
    return np.vdot(swap, f @ signed @ f.conj().T).real


def read():
    states, layers = src.inputs()
    ref = states["reference"]
    chart = src.shared_relays.preparation(4)
    x, y, theta = phase_reader(chart)
    p = pair_odds(ref, layers)
    step = theta / gap(p[0])
    a, b = layers_from_rates(p, step)
    for measured, registered in zip((a, b), layers, strict=True):
        assert np.max(abs(measured - registered)) < 1e-12
    f = b @ a
    simultaneous = expm(-1j * theta * sum(odd_operators()))

    def pack(v):
        return np.rint(UNIT * np.asarray(v)).astype(int).tolist()

    return dict(
        chart=chart,
        source=sha256(src.OUT.read_bytes()).hexdigest(),
        unit=UNIT,
        phase_probabilities=pack([x, y]),
        odd_at_visit=pack(p),
        gap=pack(gap(p[0])),
        phase=pack(theta),
        advance_magnitude=pack(step),
        sign_products={
            key: pack([sign_product(rho, f), sign_product(rho, f @ f)])
            for key, rho in states.items()
        },
        simultaneous_product=pack(sign_product(ref, simultaneous)),
        conjugate_product=pack(sign_product(ref, f.conj())),
        changed_input_odd=pack(pair_odds(states["second_harmonic"], layers)),
        proper_seconds=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
