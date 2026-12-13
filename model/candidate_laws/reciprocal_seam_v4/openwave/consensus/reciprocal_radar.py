"""Reciprocal colour timing and an independent test of assigning action to a link."""

from hashlib import sha256
import json
from math import log, pi
from pathlib import Path

import numpy as np

from . import (
    area_action as a,
    duration_source as d,
    local_duration as l,
    volume_response as v,
)
from ...research.free_records.box import cli
from ...runner import check

EYE = a.IDENTITY
EPS = 1e-4


def local(ray, holder):
    k = a.NAMES.index(holder)
    return np.kron(np.eye(3**k), np.kron(ray, np.eye(3 ** (2 - k))))


def evolve(u, rho):
    return u @ rho @ u.conj().T


def reply(sigma, holder, colour):
    # Measure the replying holder locally, then permute its known colour
    # to the requested value. This keeps its charge. No stock is replaced.
    k = a.NAMES.index(holder)
    axes = np.moveaxis(sigma.reshape((3,) * 6), (k, k + 3), (0, 1))
    out = np.zeros_like(axes)
    out[colour, colour] = np.trace(axes, axis1=0, axis2=1)
    return np.moveaxis(out, (0, 1), (k, k + 3)).reshape(27, 27)


def survey(rho, visits, sender, delay=0):
    """Every arm records both answers. The random reply key is independent."""
    u = visits[0]
    rim = 12 if sender == 16 else 16
    rows = np.zeros(
        (2, 4 + 2 * delay)
    )  # rim yes, then sender matches at 1,...,3+2 delay
    for ray in v.settings():
        send = local(ray, sender)
        hit = local(ray, rim)
        for mark, op in enumerate((EYE, EYE + (1j - 1) * send)):
            first = evolve(u @ op, rho)
            rows[mark, 0] += a.mean(first, hit) / 12
            for bit, p in enumerate((EYE - hit, hit)):
                part = p @ first @ p
                for key in range(3):
                    obs = local(np.diag(np.eye(3)[key]), sender)
                    trial = part
                    for k in range(1, 3 + 2 * delay):
                        rows[mark, k] += a.mean(trial, obs) / 36
                        if k < 2 + 2 * delay:
                            trial = evolve(visits[k % 2], trial)
                    # Re-encode only after the intervening wait. A stopped
                    # copy immediately before this contact has the same rates.
                    trial = reply(trial, rim, key if bit else (key + 1) % 3)
                    rows[mark, -1] += a.mean(evolve(u, trial), obs) / 36
    np.testing.assert_allclose(rows[:, 1:-1], 1 / 3, atol=2e-14, rtol=0)
    np.testing.assert_allclose(rows[:, -1], 1 / 6 + rows[:, 0] / 2, atol=2e-14, rtol=0)
    return rows


def coherent(rho, visits):
    # Incompatible comparison. No colour recorded at the rim.
    u, w = visits
    rows = np.zeros((2, 3))
    for ray in v.settings():
        center, rim = local(ray, 16), local(ray, 12)
        for i, tag in enumerate((EYE, EYE + (1j - 1) * center)):
            for j, z in enumerate((1, -1, 1j)):
                flight = u @ w @ (EYE + (z - 1) * rim) @ u @ tag
                rows[i, j] += a.mean(evolve(flight, rho), center) / 12
    diff = rows[1] - rows[0]
    turns = diff[1:] - diff[0]
    return dict(
        ports=rows.tolist(),
        contrasts=turns.tolist(),
        mean_odd=float(1 / 3 + turns[0] - 2 * turns[1]),
    )


def trial(rho, visits, g):
    assert np.linalg.eigvalsh(rho).min() >= -1e-13
    np.testing.assert_allclose(a.triple() @ rho, rho, atol=2e-14, rtol=0)
    repeat = d.repeat(rho, visits[0])
    x = 3 - 4 * repeat
    y = a.mean(a.pair(rho, 1), a.ODD)
    held = coherent(rho, visits)
    assert abs(held["mean_odd"] - (x + y) / 2) < 1e-13
    rows = {}
    for sender in (16, 12):
        rates = survey(rho, visits, sender)
        tag, echo = (rates[1] - rates[0])[[0, -1]]
        assert abs(1 / 3 + 2 * tag - x) < 1e-13
        assert abs(1 / 3 + 4 * echo - x) < 1e-13
        assert abs(echo) > 2 * EPS
        rows[str(sender)] = rates.tolist()
    return dict(
        sender=rows,
        local_repeat=repeat,
        odd=x,
        relative_duration_response=2 * g * x,
        coherent=held,
    )


def read(mounted=False):
    raw = Path(l.__file__).with_suffix(".json").read_bytes()
    source = json.loads(raw)
    check(l.read(mounted), source)
    visits = a.layer_matrices()
    ref, (shift, _) = v.prepare()
    _, _, hidden, _ = l.directions(visits)
    g = source["g"]
    rows = {}
    for name, rho in (
        ("reference", ref),
        ("minus", ref - v.STEP * shift),
        ("plus", ref + v.STEP * shift),
        ("hidden", ref + l.STEP * hidden),
    ):
        rows[name] = trial(rho, visits, g)
        np.testing.assert_allclose(a.pair(rho, 1), a.pair(ref, 1), rtol=0, atol=2e-14)
    later = survey(ref, visits, 12, delay=1)
    blind = survey(EYE / 27, visits, 16)
    np.testing.assert_allclose(blind[0], blind[1], atol=2e-14, rtol=0)
    slope = log(9 / 8)
    scale = 2 * pi * g
    return dict(
        **{
            key: source[key]
            for key in ("release", "seed", "manifest_sha256", "holders", "g")
        },
        local_duration_sha256=sha256(raw).hexdigest(),
        step=v.STEP,
        trials=rows,
        delayed_at_12=later.tolist(),
        uniform_control=blind.tolist(),
        required_probability_error=EPS,
        corrected_half_return_counts=(3 - 1) / 2,
        proper_radius=None,
        entropy_slope=slope,
        uniform_radius_ratio=5 * slope / (2 * scale),
        segment_radius_ratio=[4 * slope / (3 * scale), 2 * slope / scale],
        segment_residual_at_unit_ratio=scale / 2 - slope,
    )


if __name__ == "__main__":
    cli(read, __file__)
