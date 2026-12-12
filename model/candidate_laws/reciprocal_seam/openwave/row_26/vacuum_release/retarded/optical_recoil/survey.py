"""Read the change of the stopped probe's direction-dependent response."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..release import mesh

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "release"
AXES = mesh.U[:3] @ mesh.B
LOCATIONS = mesh.V @ mesh.B / 3
STEPS = LOCATIONS - np.roll(LOCATIONS, 1, axis=0)
TURN = np.array([0, 1, -1, 2]) * np.pi
FACTOR = 144 * np.pi * mesh.K**2 / (8 * mesh.C)


def direction_matrix(curvature):
    xx, up, down = curvature
    off = (up - down) / np.sqrt(3)
    return np.array([[xx, off], [off, (2 * up + 2 * down - xx) / 3]])


def decode(work):
    return direction_matrix((work[:, 3] - work[:, 0]) / 8)


def projected(x, v):
    return v @ x @ v


def directional_loss(work, change, axis):
    m, dm = decode(work), decode(change)
    T = np.array([-axis[1], axis[0]])
    return np.array([projected(dm, r) / projected(m, r) for r in (axis, T)])


def signed(G, positions, steps):
    F, _, (d, y) = mesh.propagate(G, positions, steps, single=True)
    return F ** (9 / 16), d, y


def reading(sample, detuning, T, base, rows):
    F, d, y = sample
    k = np.array([a["kick"] for a in rows])
    dk = np.array([a["correction"] for a in rows])
    # The two active orders interfere. The two quiet orders also enter the
    # change of the stopping kick. All results are normalized per work gap.
    lag = np.arange(T + 1)
    slot = T - lag
    window = mesh.window(slot * mesh.C / (2 * base))
    x = 12 * d[: T + 1]
    z = 12 * y[: T + 1]
    impulse = TURN[None, :, None] * AXES[:, None, :]
    phase = (k @ STEPS.T)[:, None, None, :] + (impulse @ STEPS.T)[None, ...]
    raw = 0.0
    slope = 0.0
    for angles in detuning:
        u, v, j, vq, jq = angles.transpose(3, 0, 1, 2)
        a = 2 * slot[:, None, None, None] * u
        # Sum both relative signs of each write explicitly. tau labels the receiver.
        for tau in (1, -1):
            wait = np.exp(-2j * tau * T * v)
            quiet = np.exp(-2j * tau * T * vq)
            baseline = np.mean(
                wait * np.cos(2 * T * j) + quiet * np.cos(2 * T * jq), axis=1
            )
            twist = np.exp(-1j * tau * phase)
            base_reading = twist * baseline[:, None, None, :]
            raw += F * base_reading.real.sum(-1) / 48
            slope += (
                F
                * (
                    base_reading * (-1j * tau * (dk @ STEPS.T)[:, None, None, :])
                ).real.sum(-1)
                / 48
            )
            for sigma in (1, -1):
                paths = np.exp(-sigma * tau * (x - 1j * z) - 1j * sigma * a)
                summed = np.einsum("t,trij->rj", window, paths * wait)
                # The two source signs differ only on the occupied sector.
                slope += F * (twist * summed[:, None, None, :]).imag.sum(-1) / 144
    return 1 - raw, -slope


def result():
    recoil = (SOURCE / "recoil.json").read_bytes()
    domain = (SOURCE / "readings.json").read_bytes()
    packet = json.loads(recoil)
    recipe = json.loads(domain)[-1]
    runs = packet["runs"]
    positions = np.array([a["pos"] for a in runs[0]["rows"]])
    max_steps = max(r["steps"] for r in runs)
    E, _, G2, G = mesh.grids(recipe["period"])
    detuning = [
        mesh.detunings(E, positions, side, single=True, full=True) for side in (-1, 1)
    ]
    signal = signed(G, positions, max_steps)
    other = signed(G2, positions, max_steps)
    assert abs(signal[0] - packet["probe_unit"]) < 1e-10
    data = []
    for run in runs:
        inputs = (detuning, run["steps"], recipe["base"], run["rows"])
        work, slope = reading(signal, *inputs)
        coarse, coarse_slope = reading(other, *inputs)
        np.testing.assert_allclose(
            work, [a["work"] for a in run["rows"]], rtol=0, atol=2e-12
        )
        np.testing.assert_allclose(slope[:, :, 1], slope[:, :, 2], rtol=0, atol=1e-10)
        for i, row in enumerate(run["rows"]):
            r = row["pos"] @ mesh.B
            R = np.linalg.norm(r)
            N = r / R
            split = directional_loss(work[i], slope[i], N)
            j = split[0] - split[1]
            check = directional_loss(coarse[i], coarse_slope[i], N)
            a = packet["probe_double"] * j / (16 * R)
            data.append(
                dict(
                    pos=row["pos"],
                    release=run["steps"],
                    work=work[i].round(13).tolist(),
                    response=slope[i].round(13).tolist(),
                    radial=round(split[0], 13),
                    transverse=round(split[1], 13),
                    predicted_acceleration=round(a, 15),
                    observed_acceleration=round(row["inward"], 15),
                    fractional_split_ratio=round(j * R / FACTOR, 7),
                    coarse_ratio=round((check[0] - check[1]) / j, 7),
                )
            )
    return dict(
        coefficient=FACTOR,
        tag_visibility=signal[0],
        double_visibility=packet["probe_double"],
        recoil_sha256=sha256(recoil).hexdigest(),
        recipe_sha256=sha256(domain).hexdigest(),
        rows=data,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    observed = result()
    if args.verify:
        stored = json.loads((HERE / "readings.json").read_bytes())
        assert observed.keys() == stored.keys()
        for a, b in zip(stored["rows"], observed["rows"], strict=True):
            assert a.keys() == b.keys()
            for key in a:
                np.testing.assert_allclose(a[key], b[key], rtol=1e-7, atol=2e-11)
        for key in observed:
            if key.endswith("_sha256"):
                assert stored[key] == observed[key]
            elif key != "rows":
                np.testing.assert_allclose(
                    stored[key], observed[key], rtol=0, atol=1e-12
                )
        print("Verified the two release times and seven sightlines.")
    else:
        print(json.dumps(observed, indent=2))
