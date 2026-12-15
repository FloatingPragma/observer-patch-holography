"""Test a proposed reference on the first return of the three lower flags."""

import json
from pathlib import Path

import numpy as np

from . import aged_signs, frame_entropy as h
from .response_ranges import Q, S
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")
TEAMS = {"local": [0, 2, 3], "other": [1, 4, 5], "full": list(range(6))}
HORIZON = 8


def apparatus(key, f):
    _, _, (a, b), lower, launch = h.r.md.second.apparatus(key, f)
    prices = h.r.md.meter(key, f).diagonal().real
    return b @ a, lower.astype(int), launch[:, 1:], h.price(prices)


def labels(lower, monitor):
    if monitor == "binary":
        return lower[:, TEAMS["local"]].any(axis=1).astype(int)
    team = TEAMS[monitor]
    return lower[:, team] @ (1 << np.arange(len(team)))


def passive(u, v, lines):
    """Compare terminal match rates with no earlier monitoring."""
    matches = {}
    for t in (1, 2, 3):
        amplitude = v.T @ np.linalg.matrix_power(u, t) @ v
        matches[str(t)] = amplitude.conj().T @ amplitude
    matches["delayed"] = (lines @ lines).sum(axis=0)
    out = {}
    for name, effect in matches.items():
        uniform = (S @ effect @ S).real
        require(abs(effect @ S - uniform * S) < 1e-11, "sector separation")
        limits = np.linalg.eigvalsh(Q.T @ effect @ Q)
        require(min(uniform, *limits) > 0, "positive match")
        out[name] = dict(
            uniform=round(float(uniform), 10),
            other_extrema=np.round(limits, 10).tolist(),
            odds_factors=np.round(limits / uniform, 10).tolist(),
        )
    return out


def returns(u, lower, v, monitor, rho, steps=HORIZON):
    """All first-return outputs, unnormalized. Never identify a neutral slot."""
    codes = labels(lower, monitor)
    target = np.sum(v, axis=1) > 0
    require(np.array_equal(codes == codes[target][0], target), "return code")
    keep = (codes[:, None] == codes[None, :]) & ~target[:, None]
    x = v @ rho @ v.T
    out = []
    for _ in range(steps):
        x = u @ x @ u.conj().T
        out.append(v.T @ x @ v)
        x *= keep
    require(abs(np.trace(sum(out)) + np.trace(x) - np.trace(rho)) < 1e-12, "all trials")
    return np.asarray(out)


def history(u, lower, v, p):
    """Two local histories whose unitaries generate both neutral transpositions."""
    eye = np.eye(3)
    first = (eye + 1j * eye[[1, 0, 2]]) / (1 + 1j)
    next_turn = (eye + 1j * eye[[0, 2, 1]]) / (1 + 1j)
    all_lower = (labels(lower, "local") == 7)[:, None]
    direct = v.T @ u @ v
    via = v.T @ u @ (all_lower * (u @ v))
    rates = []
    change = 0.0
    for block, turn in ((direct, first), (via, next_turn @ first)):
        scalar = np.trace(turn.conj().T @ block) / 3
        require(abs(block - scalar * turn) < 1e-12, "return turn")
        rates.append(float(abs(scalar) ** 2))
        small = Q.T @ block @ Q
        change += np.linalg.norm(small @ p - p @ small) ** 2 / (2 * np.trace(p).real)
    require(min(rates) > 0.01 and change > 0.002, "noncommuting histories")
    return rates, float(change)


def panel(key, f):
    u, lower, v, p = apparatus(key, f)
    rates, gain = history(u, lower, v, p)
    # Work per unit weight m. The symmetric input contributes zero to all odd rates.
    k = 2 * h.minimum(p, 0.5)
    rho = Q @ k @ Q.T
    equal = Q @ Q.T / 2
    pilot = float(k[0, 0].real)
    records = {}
    for monitor in (*TEAMS, "binary"):

        def cumulative(state):
            arm = returns(u, lower, v, monitor, state)
            return (Q[:, 0] @ arm @ Q[:, 0]).real.cumsum()

        arm = cumulative(rho)
        require(abs(cumulative(np.outer(S, S))) < 1e-12, "uniform control")
        control = cumulative(equal)
        require(control < 0.5, "no crossing on equal modes")
        require(arm[-1] - pilot > 0.003, "first-hit excess")
        records[monitor] = dict(
            first_excess_sweep=int(np.flatnonzero(arm > pilot)[0] + 1),
            cumulative_odd=np.round(arm, 10).tolist(),
            excess_at_eight=round(float(arm[-1] - pilot), 10),
            equal_modes_at_eight=round(float(control[-1]), 10),
        )
    return dict(
        launch_odd=round(pilot, 10),
        history_probabilities=np.round(rates, 10).tolist(),
        local_action_increase_lower=round(gain, 10),
        monitors=records,
        terminal_match=passive(u, v, aged_signs.effects(key, f)[-1]),
    )


def report():
    key, homes = h.r.v.find(h.r.md.GROUP)
    return dict(
        group=h.r.md.GROUP,
        homes=homes.tolist(),
        manifest_sha256=h.r.v.o.ci.g.PIN,
        orders_sha256=h.r.v.o.PIN,
        monitored_signs_and_action_gain_per_unit_weight=True,
        local_histories=["000", "111,000"],
        fields={str(f): panel(key, f) for f in h.r.v.FIELDS},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
