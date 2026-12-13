"""Infer the stationary duration Hessian from two records on holder 16."""

from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from . import duration_source as d
from . import local_duration as local
from ...research.free_records.box import cli
from ...runner import check


def predict(r, agreement, g):
    """Stationary sweep, no alternating triple. Costs are in radians per sweep."""
    p = 3 - 4 * r
    c = (24 * agreement - 16 - p) / 28
    h = 32 * g**2 * c
    return dict(
        adjacent_odd=p,
        derivative_each=d.ELECTRIC + 2 * g * p,
        common_second=h / 7,
        opposite_second=-h,
        mixed_partial=2 * h / 7,
        adjacent_odd_cross=h / (7 * g),
        adjacent_entropy_cross=log((1 - p) / (2 * p)) * h / (7 * g)
        if 0 < p < 1
        else None,
        predicted_port_differences=[c, 5 * c / 4],
    )


def ports(rho, visits, delay, mark=False):
    """Coherently compare odd at launch A against odd just before B at 1 or 3."""
    u, w = visits
    _, _, x, y = d.setup(visits)
    v = u @ np.linalg.matrix_power(w @ u, delay)
    late, early = y @ v, -1j * v @ x
    if mark:
        effects = [late.conj().T @ late + early.conj().T @ early] * 2
    else:
        effects = [k.conj().T @ k for k in (late + early, late - early)]
    return [d.a.mean(rho, e) / 4 for e in effects]


def read(mounted=False):
    raw = Path(local.__file__).with_suffix(".json").read_bytes()
    parent = json.loads(raw)
    check(local.read(mounted), parent)
    visits = d.a.layer_matrices()
    f = d.setup(visits)[0]
    branches = tuple(d.branches(f))
    ref, _, hidden, _ = local.directions(visits)
    rows = {}
    for name, s in (("reference", 0), ("hidden_plus", 1), ("hidden_minus", -1)):
        data = parent["trials"][name]
        pred = predict(
            data["one_visit_repeats"][0],
            data["two_three_visit_agreement"][0],
            parent["g"],
        )
        weights = [
            5 / 13 - s / 12,
            4 / 13 + s * (1 + sqrt(7)) / 24,
            4 / 13 + s * (1 - sqrt(7)) / 24,
        ]
        assert min(weights) > 0
        rho = sum(w * p for w, p in zip(weights, branches, strict=True))
        np.testing.assert_allclose(
            rho, ref + s * local.STEP * hidden, atol=1e-14, rtol=0
        )
        np.testing.assert_allclose(f @ rho, rho @ f, atol=1e-14, rtol=0)
        observed = [ports(rho, visits, n) for n in (0, 1)]
        marked = ports(rho, visits, 1, mark=True)
        np.testing.assert_allclose(
            [a - b for a, b in observed],
            pred["predicted_port_differences"],
            atol=1e-14,
            rtol=0,
        )
        np.testing.assert_allclose(
            [sum(t) for t in [*observed, marked]],
            pred["adjacent_odd"],
            atol=1e-14,
            rtol=0,
        )
        rows[name] = dict(**pred, plus_minus_at_1_3=observed, marked_at_3=marked)
    return dict(
        **{
            k: parent[k] for k in ("release", "seed", "manifest_sha256", "holders", "g")
        },
        local_duration_sha256=sha256(raw).hexdigest(),
        trials=rows,
        proper_lapse=None,
        geometric_response=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
