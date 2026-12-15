"""Unconditioned first-return timing and the odd comparison on the 02 pair."""

import json
from pathlib import Path

import numpy as np

from . import pair_chart as pair
from ..row_26 import return_frame as rf
from ..row_26 import response_ranges as r

OUT = Path(__file__).with_suffix(".json")
N = 9
UNIT, X, Y, Z = r.PAULI


def rates(setup, rho):
    """Rates per launch, with missed returns left in the denominator."""
    u, lower, v = setup
    stops = rf.returns(u, lower, v, "full", rho, N)
    odd = (r.Q[:, 0] @ stops @ r.Q[:, 0]).real
    return odd, stops.trace(axis1=1, axis2=2).real - odd


def station(setup, sign):
    # Positive pilots with odd counts, negative pilots with even counts.
    pilots = [UNIT, UNIT + sign * X, UNIT + sign * Y, UNIT + sign * Z]
    raw = np.array([rates(setup, r.Q @ p @ r.Q.T / 2)[int(sign < 0)] for p in pilots]).T
    x = 2 * raw
    x[:, 1:] -= x[:, :1]
    return raw, x


def backward(setup):
    """Pull the odd effect back from each possible return. Keep all 19 miss bins."""
    u, lower, v = setup
    flags = rf.labels(lower, "full")
    hold = (flags[:, None] == flags[None, :]) & (flags[:, None] != 50)
    basis = v @ r.Q
    effect = r.pure(basis[:, 0])
    vectors = []
    for _ in range(N):
        effect = u.conj().T @ effect @ u
        vectors.append(r.coordinates(basis.T @ effect @ basis))
        effect *= hold
    tail = []
    for value in sorted(set(flags) - {50}):
        block = effect[np.ix_(flags == value, flags == value)]
        assert np.linalg.norm(block @ r.S) < 1e-12
        tail.append(r.coordinates(r.Q.T @ block @ r.Q))
    return np.array(vectors), np.array(tail)


def norm(x):
    return np.linalg.norm(x[..., 1:], axis=-1)


def interval(x):
    return np.sqrt(np.maximum(0, x[..., 0] ** 2 - norm(x) ** 2))


def pack(x):
    return np.asarray(x).round(12).tolist()


def panel(key, field):
    setup = rf.apparatus(key, field)[:3]
    a, x = station(setup, 1)
    b, y = station(setup, -1)
    z, tail = backward(setup)
    assert max(np.max(abs(x - y)), np.max(abs(x - z))) < 1e-12
    assert np.min(x[1:, 0] - norm(x[1:])) > 0.01
    # The only immediate return is exactly proportional to the 02-odd ray.
    assert np.max(abs(x[0] - x[0, 0] * np.array([1, 0, 0, 1]))) < 1e-12
    x[0, 1:] = [0, 0, x[0, 0]]
    events = np.cumsum(x[:5], axis=0)
    edges = x[:4]
    ratio = 1.5
    gain = np.linalg.solve(events[:4], ratio ** np.arange(4))
    gain /= gain[0]
    assert norm(gain) < 0.96
    witness = np.diff(x[1:5], n=3, axis=0)[0]
    assert witness[0] + norm(witness) < -0.001
    # Price read out on independent copies without monitoring during flight.
    price = r.Q.T @ r.md.meter(key, field) @ r.Q
    cost = r.coordinates(price)
    weights = np.linalg.solve(edges.T, cost)
    assert sum(abs(weights)) < 22
    assert np.max(x[1:, 2] - 0.1 * (x[1:, 0] - x[1:, 3])) < -0.001
    assert np.min(tail[:, 0]) > 0.026
    assert np.max(norm(tail) / tail[:, 0]) < 0.058
    assert cost[2] - 0.1 * (cost[0] - cost[3]) > 0.0037
    recovery = {}
    for name, rho in {**r.ARMS, "symmetric": r.pure(r.S)}.items():
        hits, _ = rates(setup, rho)
        k = r.Q.T @ rho @ r.Q
        estimate = np.linalg.solve(edges / 2, hits[:4])
        assert np.linalg.norm(estimate - r.coordinates(k)) < 1e-11
        assert abs(hits[:4] @ weights - np.trace(price @ k)) < 1e-11
        assert abs(x[4] @ estimate / 2 - hits[4]) < 1e-12
        recovery[name] = dict(
            first_five=pack(hits[:5]), predicted_price=pack(hits[:4] @ weights)
        )
    return dict(
        raw_0_odd=pack(a),
        raw_2_even=pack(b),
        increments=pack(x),
        minimum_singular=pack(np.linalg.svd(edges, compute_uv=False)[-1]),
        interval_per_step=pack(interval(edges)),
        interval_2_to_8=pack(interval(events[3] - events[0])),
        centred_log_steps=pack(np.diff(np.log(events[:, 0]))),
        fitted_gain=pack(gain),
        fitted_ratios=pack((events[1:] @ gain) / (events[:-1] @ gain)),
        fourth_difference=pack(witness),
        fourth_difference_ceiling=pack(witness[0] + norm(witness)),
        action_weights=pack(weights),
        action=pack(cost),
        action_residual=pack(cost[2] - 0.1 * (cost[0] - cost[3])),
        tail_minimum_trace=pack(min(tail[:, 0])),
        tail_maximum_polarization=pack(max(norm(tail) / tail[:, 0])),
        held=recovery,
    )


def hidden(key, panels):
    """Distinct hidden-field launches at fixed priors, with almost equal bin rates."""
    # Rounded direction in the kernel of the first seven timing rows.
    d = np.array(
        [
            [-0.08790285, -0.03318124, -0.12745520, 0.07607706],
            [0.08786775, 0.03310276, 0.12751688, -0.07602290],
        ]
    )
    basis = np.array([0.25, 0, 0, 0])
    arms = basis + np.array([1, -1])[:, None, None] * d
    assert np.all(arms[:, :, 0] > norm(arms)) and np.max(arms[:, :, 0]) < 0.5
    timing, clocks, hits, prices = [], [], [], []
    for f in (0, -1):
        panel = panels[str(f)]
        x = np.asarray(panel["increments"])
        timing.append(x / 2)
        prices.append(np.asarray(panel["action"]) / 2)
        k = pair.calibrate(pair.taps(key, f, 5)["24"][5])
        hits.append(k)
        events = np.cumsum(x[:5], axis=0)
        clocks.append(np.diff(np.log(events @ k)))
    survey = np.hstack(timing)
    delta = 2 * survey @ d.ravel()
    assert max(abs(delta)) < 1e-7
    return dict(
        field_order=[0, -1],
        offsets=pack(d),
        odd_differences=pack(delta),
        last_singular=pack(np.linalg.svd(survey, compute_uv=False)[-1]),
        unmonitored_24=pack(arms.reshape(2, 8) @ np.ravel(hits)),
        unmonitored_action=pack(arms.reshape(2, 8) @ np.ravel(prices)),
        known_field_24_log_steps=pack(clocks),
    )


def report():
    key, homes = r.v.find(r.md.GROUP)
    fields = {str(f): panel(key, f) for f in r.v.FIELDS}
    return dict(
        manifest_sha256=r.v.o.ci.g.PIN,
        group=r.md.GROUP,
        homes=homes.tolist(),
        matched_writes=list(range(2, 2 * N + 1, 2)),
        rate_resolution_required=1e-6,
        fields=fields,
        hidden=hidden(key, fields),
        physical_clock_assignment=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
