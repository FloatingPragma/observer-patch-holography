"""One moving source. Compare a charged time hand and a pilot at the same pulse age."""

import argparse
import json
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.integrate import quad
from scipy.special import jv

from ..standing import compare as c
from .. import flight as f

HERE = Path(__file__).resolve().parent
SOURCE = (
    HERE.parents[4]
    / "row_26/vacuum_release/retarded/cold/region/disk/causal/readings.json"
)
P = 384
U = c.modes.U
H, K, Q = f.H, f.K, 4
CLOCK = 1 / 32
X = np.arange(-8, 9)
FACES = np.column_stack((X, 0 * X))
STATIONS = np.array([[-1, 2], [1, 2]])[:, None, :] + c.OFFSETS


def sources(name):
    i, j = np.mgrid[-16:16, -16:16]
    z = (
        (i * i + i * j + j * j == 0).astype(float)
        if name == "one"
        else np.sqrt(K) * np.maximum(0.0, 1 - (i * i + i * j + j * j) / 25) ** 3.5
    )
    b = np.zeros_like(z)

    def gradient(a):
        return np.stack([a - np.roll(a, d, (0, 1)) for d in U[:3]])

    return z, b, gradient


def advance(z, b):
    b = b - H * (6 * z - sum(np.roll(z, d, (0, 1)) for d in U))
    return z + H * b, b


@lru_cache(None)
def vacuum():
    x = np.pi * np.arange(P) / P
    a, d = x[:, None], x[None, :]
    lam = 4 * (np.sin(a) ** 2 + np.sin(d) ** 2 + np.sin(a - d) ** 2)
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    power = np.sqrt(lam / (1 - lam / 36)) / 36
    v = np.exp(-power.mean() / 2)
    seam = Q**2 * 4 * np.sin(a) ** 2 * power / np.where(lam, lam, 1) ** 2
    return v, seam, theta


def fringe(t):
    _, a, theta = vacuum()
    return np.exp(np.mean(a * (np.cos(t * theta) - 1)))


def hand(t, phase):
    F = fringe(t)
    raw = np.cos(phase)
    blank = np.cos(CLOCK) + 1j * F * np.sin(CLOCK)
    signal = np.cos(CLOCK) + 1j * F * raw * np.sin(CLOCK)
    loss = np.angle(blank) - np.angle(signal)
    # Infer contrast from each independent ratio of hand advances.
    ref = np.broadcast_to(blank, signal.shape).copy()
    tan0 = np.tan(np.angle(ref))
    deficit = (tan0 - np.tan(np.angle(signal))) / tan0
    inferred = K / (H * Q**2) * np.sum(deficit)
    assert np.min(raw) > 0
    exact = K / (2 * H * Q**2) * np.sum(phase**2)
    return dict(
        reference=F,
        peak_phase=np.max(abs(phase)),
        max_lag=loss.max(),
        rms_estimate=exact,
        hand_estimate=inferred,
    )


@lru_cache(None)
def reference(slot, width):
    # The plane pilot is emitted at count 0. The moving disk is launched
    # at count slot-t. The one possible meeting always occurs at slot.
    raw = f.lens.signal(f.END)
    g = f.lens.green(f.END - slot, FACES, STATIONS.reshape(-1, 2))
    v = vacuum()[0]
    j = v**4 * np.sin(2 * raw[slot, 0] / K)
    response = np.pad(g, ((slot, 0), (0, 0), (0, 0))) * j / len(X)
    free = raw[:, 2 + c.OFFSETS[:, 1]]
    blank = free[:, None, :] + response.sum(axis=2).reshape(-1, 2, 7)
    return f.lens.smooth(blank, width), response


def pilot(b, slot=68, width=96):
    base, response = reference(slot, width)
    centre = len(b) // 2
    reduction = -2 * np.sin(b[centre + X, centre] / K) ** 2
    delta = f.lens.smooth(response @ reduction, width).reshape(-1, 2, 7)
    n = np.arange(len(base))
    y = base[:, :, 0]
    d = delta[:, :, 0]
    T = n @ (y * y) / (y * y).sum(axis=0)
    gain = (n[:, None] - T) * d
    delay = (gain * (2 * y + d)).sum(axis=0) / ((y + d) ** 2).sum(axis=0)
    slope = 2 * (gain * y).sum(axis=0) / (y * y).sum(axis=0)

    def momentum(y, g):
        grad = g[:, :, 1:] @ (U @ c.modes.BASIS) / 3
        return -np.einsum("ti,tij->ji", np.gradient(y[:, :, 0], axis=0), grad)

    vx, vy = momentum(base, base)
    dx, dy = momentum(base, delta) + momentum(delta, base)
    derivative = (vy * dx - vx * dy) / (vx**2 + vy**2)
    return dict(
        delay=delay.tolist(),
        bearing_slope=derivative.tolist(),
        slope=slope.tolist(),
        bearing=c.bearing(base, delta).tolist(),
    )


def trial(name, chart):
    records = [r for r in chart["records"] if r["profile"] == name]
    work = records[0]["work"]
    z, b, gradient = sources(name)
    history = np.zeros_like(z)
    data = []
    for t, r in enumerate(records):
        assert t == r["age"]
        assert abs(r["work"] - work) < 1e-13
        delta = [
            (records[0][k] - r[k]) * R
            for k, R in zip(("inner", "outer"), chart["radii"], strict=True)
        ]
        phase = Q * H / K * gradient(history)
        clock = hand(t, phase)
        timing = pilot(b)
        row = dict(
            age=t,
            target=delta,
            clock=clock,
            light=timing,
            early=pilot(b, 51),
            late=pilot(b, 72),
        )
        if t:
            price = np.pi * f.C * t * t * work
            row["ratios"] = dict(
                entropy=(np.asarray(delta) / price).tolist(),
                clock=clock["hand_estimate"] / (t * t * work),
                rms=clock["rms_estimate"] / (t * t * work),
            )
        data.append(row)
        history += z
        z, b = advance(z, b)
    # Extend the response on the same chart after the pulse has crossed the original collar. No entropy extrapolation.
    late = []
    z, b, _ = sources(name)
    z, b = np.pad(z, 64), np.pad(b, 64)
    for age in range(1, 65):
        z, b = advance(z, b)
        if age in (16, 32, 64):
            late.append(dict(age=age, light=pilot(b)))
    return dict(work=work, ages=data, later=late)


def scaled_clock(tau):
    # Wave-limit work-weighted squared sinc for the unit smooth profile.
    return quad(
        lambda r: jv(4.5, r) ** 2 / r**6 * np.sinc(f.C * tau * r / np.pi) ** 2,
        0,
        300,
        epsabs=2e-16,
        epsrel=1e-11,
        limit=300,
    )[0]


def run():
    chart = next(
        v for v in json.loads(SOURCE.read_text())["charts"] if v["period"] == P
    )
    return dict(
        period=P,
        continuum={
            str(t): scaled_clock(t) / scaled_clock(0) for t in (0.2, 0.4, 1.0, 2.0)
        },
        cuts=chart["radii"],
        one=trial("one", chart),
        smooth=trial("smooth", chart),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    payload = run()
    if parser.parse_args().verify:
        if not __debug__:
            raise RuntimeError("Assertions required")
        f.verify(payload, json.loads((HERE / "readings.json").read_text()))
        print("Verified both pulse histories, the charged hand and the interior pilot.")
    else:
        print(json.dumps(payload, indent=2, allow_nan=False))
