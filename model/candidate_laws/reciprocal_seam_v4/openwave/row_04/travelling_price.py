"""Active work around the lower in flight, including the field string and controls."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...research.free_records.box import cli
from . import partner_kick as kick

N = kick.N
SITES = np.arange(N)
SEPARATE = ~np.eye(N, dtype=bool)
ODD = (SITES >= 72) & (SITES < 128) & (SITES % 2 == 1)
DISTANCE = np.maximum(0, np.maximum(72 - SITES, SITES - 128))
CENTRE = 100
STARTS = tuple(range(0, 60, 5)) + (600,)


def lower(v):
    """Rows locate the charge. Columns locate U after skipping that row."""
    return v[SEPARATE].reshape(N, N - 1)


def blank_step(w, device, e):
    """Uniform neutral order. Propagate each column in the mixture of L launches."""
    g = device.g
    d = device.d[e] / 2
    omega = np.hypot(g, d)
    u = np.exp(-1j * g)
    q = np.sin(omega) / omega
    left = u * (np.cos(omega) + 1j * d * q)
    right = u * (np.cos(omega) - 1j * d * q)
    hop = 1j * g * q * u
    cost = device.price.copy()
    # Split off the mean electric price on each active doublet.
    cost[e] += d
    cost[e + 1] -= d
    kick.guide.drift(w, cost)
    w[e], w[e + 1] = (
        left[:, None] * w[e] + hop[:, None] * w[e + 1],
        right[:, None] * w[e + 1] + hop[:, None] * w[e],
    )


def charge(w, f, g, e):
    p = np.sum(abs(w) ** 2, axis=1)
    odd = g * np.sum(abs(w[e] - w[e + 1]) ** 2, axis=1)
    return (
        p,
        odd,
        [
            (6 * f + 9) * p[ODD].sum() / 108,
            DISTANCE @ p / 12,
            odd.sum(),
            p[CENTRE:].sum(),
        ],
    )


def reading(v, w, f, g, e):
    p, occupied, main = charge(lower(v), f, g, e)
    _, _, moving = charge(w, f, g, e)
    delta = e[None, :] + 0.5 - SITES[:, None]
    cost = g * abs(v[:, e] - v[:, e + 1]) ** 2
    cost[abs(delta) < 1] = 0  # all L-bearing contacts already counted
    near = abs(delta) <= 6.5
    fixed = abs(e + 0.5 - CENTRE) <= 6.5
    core = ODD & (abs(SITES - CENTRE) <= 6)
    neutral = [
        cost.sum(),
        cost[near].sum(),
        cost[:, fixed].sum(),
        cost[:, e >= CENTRE].sum(),
    ]
    centred = occupied[fixed].sum() + (6 * f + 9) * p[core].sum() / 108
    return np.array([*main, *moving, *neutral, centred])


def local_check(v, device, f):
    """Price one matching twice, then remove electric evolution as a control."""
    e = np.array(device.layers[0])

    def bank(u):
        test = reading(u, lower(u), f, device.g, e)
        return [test[0] + test[1], test[2], test[8]]

    regular, changed = v.copy(), v.copy()
    kick.step(regular, device, e)
    kick.guide.turn(changed, e, np.zeros_like(device.d), device.g)
    return np.round([bank(v), bank(regular), bank(changed)], 12).tolist()


def trial(device, f, packet, row):
    cells = (SITES - kick.guide.X) // 2
    raw = packet * np.exp(1j * row["pitch"] * cells[:, None])
    v = device.align(raw, inverse=True)
    endpoints = local_check(v, device, f)
    w = lower(v).copy()
    samples = []
    for t in range(605):
        e = np.array(device.layers[t % 5])
        if t <= 60:
            assert abs(np.sum(abs(v[kick.NEAR]) ** 2) - row["stops"][t][3]) < 2e-11
        if t < 60 or t >= 600:
            samples.append(reading(v, w, f, device.g, e))
        if t < 604:
            kick.step(v, device, e)
            blank_step(w, device, e)
    data = np.array(samples)
    return dict(
        field=f,
        profile=row["profile"],
        pitch=row["pitch"],
        first_matching=endpoints,
        first_count_prices=np.round(data[:5, :3].sum(1) + data[:5, 8], 12).tolist(),
        means=np.round(data.reshape(len(STARTS), 5, -1).mean(1), 12).tolist(),
    )


def read(mounted=False):
    chart, _ = kick.guide.wiring(mounted)
    stored = Path(kick.__file__).with_suffix(".json").read_bytes()
    earlier = json.loads(stored)
    keys = ("level", "seed", "release", "archive_sha256", "manifest_sha256")
    assert all(chart[k] == earlier[k] for k in keys)
    rows = iter(earlier["trials"])
    trials = []
    for f in (-1, 0):
        device = kick.guide.Guide(chart["layers"], f)
        modes = kick.modes.candidates(f, np.pi)
        for profile, mode in zip(("first", "second"), modes, strict=True):
            for h in (0.001, -0.001):
                row = next(rows)
                assert (row["field"], row["profile"], row["pitch"]) == (f, profile, h)
                trials.append(trial(device, f, kick.impulse.spread(mode), row))
    assert next(rows, None) is None
    return dict(
        **{k: chart[k] for k in keys},
        partner_sha256=sha256(stored).hexdigest(),
        starts=list(STARTS),
        columns=[
            "electric_inside",
            "electric_outside",
            "exchange_with_L",
            "L_right",
            "blank_inside",
            "blank_outside",
            "blank_exchange",
            "blank_right",
            "exchange_without_L",
            "near_L",
            "near_start",
            "right",
            "near_start_electric_and_L",
        ],
        trials=trials,
    )


if __name__ == "__main__":
    cli(read, __file__)
