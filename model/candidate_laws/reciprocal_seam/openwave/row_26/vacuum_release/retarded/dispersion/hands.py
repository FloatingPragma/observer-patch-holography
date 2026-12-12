"""Read a local clock against an idle reference and predict the marker velocity."""

import argparse
import json
from pathlib import Path
import numpy as np
from ..clock_pair.shield import drive
from . import action as a

HERE = Path(__file__).resolve().parent


def contrasts(z, u, v, f):
    # With the idle alternative retained, two pi exposures insert iS
    # apiece. Sum the four crossing amplitudes directly by positive lag.
    t = np.arange(len(f))
    records = np.zeros(len(f), complex)
    for sigma in (-1, 1):
        for tau in (-1, 1):
            early = f * np.exp(2j * sigma * u * t)
            late = f * np.exp(-2j * tau * v * t)
            exposure = np.correlate(late, early, mode="full")[len(t) - 1 :]
            records -= exposure * np.exp(-16 * sigma * tau * (z[0] - 1j * z[1])) / 4
    return records


def charges():
    left = drive.orders(0)
    right = drive.orders(1)
    assert np.array_equal(left[0] + left[1], right[0] - right[1])
    return np.array([left[0] - left[1], left[0] + left[1], right[0] + right[1]])


def clocks(r, f, dy, x, F, references):
    # Conditional orders in the unperturbed source have weights 1:2:1.
    idle = np.zeros(2)
    values = np.zeros((2, 2))
    for j in (0, 1):
        mB, dB = drive.orders(j)
        detuning = charges() @ x @ dB
        freeze = np.cos(2 * np.arange(len(f))[:, None] * detuning)
        idle[j] = -F / np.sqrt(8) * f @ freeze @ np.array([0.25, 0.5, 0.25]) / f.sum()
        for i in (0, 1):
            mA, dA = drive.orders(i)
            u, v = dA @ x @ mB, mA @ x @ dB
            means = contrasts(dy[:, : len(f), 1 + j - i], u, v, f)
            values[i, j] = F**2 * means[1:].imag.sum() / (8 * f.sum())
    change = values.sum(0)
    scale = f @ f / f.sum()
    np.testing.assert_allclose(
        values / scale, references["earlier_at_A"], rtol=4e-7, atol=1e-18
    )
    shift = change / idle
    # Two physical receiver clocks read against a third, inactive colour.
    # The phase of the far component relative to near is their difference.
    v = a.H / 2 * (shift[1] * idle[1] - shift[0] * idle[0]) / scale
    np.testing.assert_allclose(v, references["velocities"][1], rtol=5e-7, atol=1e-18)
    return dict(
        range=int(r),
        idle=idle.tolist(),
        change=change.tolist(),
        fraction=shift.tolist(),
        velocity=v,
        half_coherence=v / 2,
        reversed=-v,
        mean_scale=scale,
    )


def run():
    E, G = a.meshes()[-1]
    _, X = drive.prices(E)
    positions = (a.DISTANCES[:, None] + [-1, 0, 1]).reshape(-1, 1) * a.U[1]
    F, _, fields = a.propagate(G, positions, max(a.TIMES), single=True)
    dy = fields[:, :, :, 0, 0].reshape(2, max(a.TIMES) + 1, len(X), 3)
    out = {}
    prior = json.loads((HERE / "action.json").read_text())["extrapolated"]
    for T in a.TIMES:
        f = a.envelope(np.arange(T + 1), T)
        out[str(T)] = [
            clocks(r, f, dy[:, :, k], x, F, prior[str(T)][k])
            for k, (r, x) in enumerate(zip(a.DISTANCES, X, strict=True))
        ]
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    result = run()
    if p.parse_args().verify:
        drive.check(result, json.loads((HERE / "hands.json").read_text()))
        print(
            "Verified all four crossing amplitudes at each lag and two clock readings."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
