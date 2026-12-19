"""Do the meters see a last-slot fair bit, and does it preserve the area cost?"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import roots_hermitenorm
from scipy.stats import norm

from ...unison_loom import balance, connection, relativity as kg
from ..causal_clock.records import words
from . import records as r

Z = norm.isf(0.01 / (2 * 142 * 6 * 2))


def information(d2, order=48):
    z, w = roots_hermitenorm(order)
    x = np.asarray(d2)[..., None]
    return np.log(2) - np.logaddexp(0, -2 * (x + np.sqrt(x) * z)) @ w / np.sqrt(
        2 * np.pi
    )


def terminal(info, tape):
    m = kg.layout(info)
    a, b, x, y = words(info, m).transpose(2, 0, 1)
    delta = tape["lo"] - tape["hi"]
    np.testing.assert_array_equal(x, (a + b) // 2 + ((a + b) % 2) * (delta > 0))
    np.testing.assert_array_equal(a + b, x + y)
    d = (x - y) * (m.slot == 2).all(1) / 2
    d[0] = 0.0
    return x - a, d


def regression(cross, precision):
    if precision <= 0:
        raise ArithmeticError("empty comparison")
    return dict(
        cross=cross,
        precision=precision,
        gain=cross / precision,
        z_zero=cross / np.sqrt(precision),
        z_unit=(cross - precision) / np.sqrt(precision),
    )


def signals(inst, tape, gain, d):
    C = inst["C"] * inst["sgn"]
    B = C * (kg.H * 6 / abs(C).sum(0))
    P = inst["P"][:, :8]
    hk = kg.H * inst["k"][:8]
    V = inst["V"][:, :8] * inst["sgn"][:, None]
    np.testing.assert_allclose(B.T @ P, V * hk, atol=1.0e-12)
    z = (2 * tape["rate"][:, :, 1] - 3 * tape["rate"][:, :, 3]) / 5
    opening = (tape["lo"] + tape["hi"]) / 2
    diff = tape["close"] - opening - (gain - d)
    R = diff + z @ B.T
    n2 = (d * d).sum(1)
    keep = n2 > 0
    var = 6 * n2 + 3 * balance.ALPHA * ((d @ B) ** 2).sum(1)
    edge = regression(
        np.sum((R * d).sum(1)[keep] * n2[keep] / var[keep]),
        np.sum(n2[keep] ** 2 / var[keep]),
    )
    noise = np.sqrt(6 + 3 * inst["alpha"][:8] * hk**2)
    residual = (diff @ P + (z @ V) * hk) / noise
    np.testing.assert_allclose(R @ P / noise, residual, atol=1.0e-11)
    u = d @ P
    direction = u / noise
    rotate = direction.reshape(len(u), 4, 2)[:, :, ::-1] * [-1, 1]
    power = (direction**2).sum(1)
    band = regression(np.sum(residual * direction), power.sum())
    null = regression(np.sum(residual * rotate.reshape(direction.shape)), power.sum())
    dates = np.flatnonzero(keep)
    ib = information(power[keep])
    ic = information((u[keep] ** 2).sum(1) / 3)
    index = (d != 0).argmax(1)
    return dict(
        writes=len(d) - 1,
        bits=int(keep.sum()),
        odd=int(4 * n2.sum()),
        positive=int((d[dates, index[dates]] > 0).sum()),
        residual_nats=ib.sum(),
        closing_nats=ic.sum(),
        max_nats=ic.max(),
        edge=edge,
        band=band,
        null=null,
    )


def turn(traces, angle):
    a, b, c, e = np.moveaxis(traces, -1, 0)
    first = (a + 1j * b) * np.exp(1j * angle / 3)
    last = (c + 1j * e) * np.exp(-1j * angle / 2)
    return np.stack([first.real, first.imag, last.real, last.imag], axis=-1)


def verify_turn(info, delta, gain, d, traces, shifted):
    """Algebra check only. Neither branch calculation is a detector observation."""
    m = connection.Mesh(info)
    layout = kg.layout(info)
    link = r.reader.pulses(r.ports.H[layout.port], delta[0] / np.sqrt(12))
    electric = np.zeros_like(link)
    for i in range(len(delta)):
        new, e = m.step(link, electric, gain[i])
        np.testing.assert_allclose(
            connection.channels(m.loops(new)), traces[i], atol=1.0e-9
        )
        if d[i].any():
            other, f = m.step(link, electric, gain[i] - 2 * d[i])
            np.testing.assert_allclose(connection.central(e - f), 2 * d[i], atol=1.0e-9)
            np.testing.assert_allclose(
                connection.channels(m.loops(other)), shifted[i], atol=1.0e-9
            )
            return
        link, electric = new, e
    raise ValueError("no terminal choice on prefix")


def cost_gradient(cal, step, trace):
    """Return twice A times the branch difference for J(x)=x'Ax."""
    v, _, (_, q, k, B, _, W, S) = cal
    L = kg.H * B / v
    Q = step[:, 0] / B
    U = L * (kg.H * step[:, 0] / 2 - step[:, 1] / k)
    return np.stack(
        [(q * q * W + trace * S - 1) * Q / B + W * U * L * kg.H / 2, -W * U * L / k],
        axis=1,
    )


def price(cal, step, center, y, var, trace):
    b = cost_gradient(cal, step, trace)
    axes = (1, 2)
    gap = (b * center).sum(axes)
    data = (b * y).sum(axes)
    err = (b * b * var).sum(axes)
    take = err > 0
    return regression(
        np.sum((gap * data)[take] / err[take]), np.sum(gap[take] ** 2 / err[take])
    )


def response(info, inst, tape, gain, d):
    n = min(len(d) - 1, r.WIDTH)
    delta = (tape["lo"] - tape["hi"])[:n]
    traces = []
    x = r.independent(info, inst, delta, traces=traces)[:, [0, 2]]
    C = inst["C"] * inst["sgn"]
    shift = turn(traces, -2 * kg.H * (d[:n] @ C))
    verify_turn(info, delta, gain, d, traces, shift)
    P = inst["P"][:, :8]
    V = inst["V"][:, :8] * inst["sgn"][:, None]

    def G(rate):
        return ((2 * rate[:, :, 1] - 3 * rate[:, :, 3]) / 5) @ V

    step = np.stack([2 * d[:n] @ P, G(np.asarray(traces) - shift)], axis=1)
    opening = (tape["lo"][1 : n + 1] + tape["hi"][1 : n + 1]) / 2
    measured = np.stack(
        [(tape["close"][:n] + opening) @ P / 2, G(tape["rate"][1 : n + 1])], axis=1
    )
    var = np.stack([np.full(8, 1.5), 3 * inst["alpha"][:8]])
    center = x - step / 2
    branch = regression(
        np.sum((measured - center) * step / (2 * var)), np.sum(step**2 / (4 * var))
    )
    cal = r.drive.scales(inst)
    return dict(
        paired=int((d[:n] != 0).any(1).sum()),
        branch=branch,
        ordinary=price(cal, step, center, measured - step / 2, var, 1 / 3),
        corrected=price(cal, step, center, measured - step / 2, var, 1),
    )


def combine(rows):
    result = {}
    for k, v in rows[0].items():
        if k == "panel":
            continue
        if isinstance(v, dict):
            result[k] = regression(
                sum(x[k]["cross"] for x in rows), sum(x[k]["precision"] for x in rows)
            )
        elif k == "max_nats":
            result[k] = max(x[k] for x in rows)
        else:
            result[k] = sum(x[k] for x in rows)
    return result


def run(root):
    cases = {}
    for panel, key, info, tape in r.receipts(root):
        inst = kg.instrument(info)
        gain, d = terminal(info, tape)
        result = signals(inst, tape, gain, d)
        row = response(info, inst, tape, gain, d)
        cases[key] = dict(panel=panel, **result, **row)
        print(key, result["bits"], row["paired"], flush=True)
    trial = json.loads((r.HERE / "trial.json").read_bytes())["cases"]
    if {k: v["panel"] for k, v in cases.items()} != {
        k: v["panel"] for k, v in trial.items()
    }:
        raise ValueError("different selection")
    groups = {
        p: combine([x for x in cases.values() if x["panel"] == p])
        for p in ("original", "clock", "validation", "receivers")
    }
    groups["combined"] = combine(list(groups.values()))
    return dict(critical=Z, groups=groups, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    report = run(parser.parse_args().root)
    (r.HERE / "fair.json").write_text(
        json.dumps(report, indent=1, allow_nan=False) + "\n"
    )
