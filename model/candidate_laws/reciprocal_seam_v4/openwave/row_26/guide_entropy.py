"""Regional sign-word responses on the seven-holder stationary comparison."""

from itertools import product
import json
from pathlib import Path

import numpy as np

from . import guide_balance as g

OUT = Path(__file__).with_suffix(".json")
SIGNS = np.array(list(product([-1, 1], repeat=7)))
SCALE = 10**12


def groups():
    # This radius range selects all and only the registered one-step neighbours.
    return [
        "".join(k for k in g.ALL if k == c or c + k in g.a.EDGES or k + c in g.a.EDGES)
        for c in g.ALL
    ]


def word_rates(rho):
    # Site basis, with 1 unmarked and 2 marked. Each product ray has
    # amplitude sign_i / sqrt(128) against a mark at i.
    return np.einsum("si,...ij,sj->...s", SIGNS, rho, SIGNS).real / 128


def local(rates, group):
    ids = [g.ALL.index(i) for i in group]
    index = (SIGNS[:, ids] > 0) @ (2 ** np.arange(len(ids))[::-1])
    return rates @ (index[:, None] == np.arange(2 ** len(ids)))


def slopes(t, r):
    ref = ((1 - r) * np.eye(7) + r * np.ones((7, 7))) / 7
    u = g.f.propagator(g.a.LAYERS, 5, t)
    tangents = u @ g.directions() @ u.conj().T / 7
    out = []
    for h in groups():
        p = local(word_rates(ref), h)
        dp = local(word_rates(tangents), h)
        assert min(p) > 0
        out.append(-dp @ np.log(p))
    return np.stack(out)


def response():
    # This calibration uses the six in the established stationary decoder.
    keys = [(8, h) for h in g.STILL]
    o, _, decoder = g.still_map()
    rates = np.stack([g.simulate(x / 7, keys) for x in g.directions()], axis=1)
    return o @ decoder[:, 1:] @ rates


def pack(values):
    return np.rint(SCALE * np.asarray(values)).astype(np.int64).tolist()


def receipt():
    arms = {}
    for name, rho, steady in g.cases():
        if not steady:
            continue
        tables = []
        for t in range(5, 9):
            u = g.f.propagator(g.a.LAYERS, 5, t)
            p = word_rates(u @ rho @ u.conj().T)
            tables.append(np.rint(128 * 7 * 16 * p).astype(int).tolist())
        arms[name] = tables
    return dict(
        manifest_sha256=g.a.DATA["manifest_sha256"],
        letters=g.ALL,
        regions=groups(),
        records=[5, 6, 7, 8],
        scale=SCALE,
        slope_order=["X/7", "Y/7"],
        action=pack(response()),
        entropy_at_half_quiet={str(t): pack(slopes(t, 0.5)) for t in range(5, 9)},
        word_denominator=128 * 7 * 16,
        words_unmixed=arms,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt()) + "\n")
