"""Read the current at the next AC and BD pulses of the charged eight-home release."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from flint import acb, arb, arb_mat, ctx
from scipy.sparse.linalg import expm_multiply

from ..journey import held

f, c, o = held.f, held.c, held.o
HERE = Path(__file__).resolve().parent
BASE = f.e.c.HERE / "held.json"


def prepare():
    z, guard, pos, launch = f.setup()
    B = np.flatnonzero(guard & pos[:, 4])
    D = z.swaps[o.EDGES.index(7)][B]
    assert len(B) == 6 and np.all(guard[D] & pos[D, 5])
    assert tuple(tuple(o.EDGES[i] for i in layer) for layer in z.layers) == (
        (3, 9, 6),
        (4, 8),
        (7, 5),
    )
    return z, guard, pos, np.column_stack((launch, launch @ held.rotate())), B, D


def sparse():
    """Full dynamics. The second bank sharply distinguishes B and D."""
    z, guard, pos, v, B, D = prepare()
    gates = [f.pulse.generator(z, layer) for layer in z.layers]
    for op in gates + gates[:-1]:
        v = expm_multiply(op, v)
    selection = np.sum(abs(v[guard]) ** 2, axis=0)
    arms = []
    for ids in (B, D):
        w = np.zeros_like(v)
        w[ids] = v[ids]
        arms.append(w)
    u = np.column_stack((arms[0] + arms[1], *arms))
    work = []

    def exposure(k):
        return np.sum((u.conj() * (u - u[z.swaps[o.EDGES.index(k)]])), axis=0).real

    def read(site):
        return np.sum(abs(u[pos[:, site - 3]]) ** 2, axis=0)

    def layer_cost(group):
        return np.pi / 4 * sum(exposure(o.EDGES[i]) for i in group) + z.electric @ (
            abs(u) ** 2
        )

    stages = [2, 0, 1, 2]
    initial = exposure(7)
    for i, h in enumerate(stages):
        if i == 1:
            cross = exposure(6)
        if i == 2:
            arrived = read(6)
        if i == 3:
            left = exposure(5)
            right = exposure(7)
            detector = bd_readout(z, u)
            assert np.max(abs(detector - right)) < 1e-13
        before = layer_cost(z.layers[h])
        u = expm_multiply(gates[h], u)
        assert np.max(abs(before - layer_cost(z.layers[h]))) < 1e-12
        if i < 3:
            work.append(layer_cost(z.layers[stages[i + 1]]) - before)
    after = read(5)
    assert np.max(abs(cross / 2 - arrived)) < 1e-13
    channels = np.vstack([initial, cross, arrived, left, right, after, *work])
    return selection, channels[:, :8], channels[:, 8:16] + channels[:, 16:]


def bd_readout(z, v):
    # Before pass-three arms. B contains no positive label.
    A, B, D = [z.owners.index(z.edges[o.EDGES.index(j)][0]) for j in (6, 7, 8)]
    words = np.array(z.words)
    charge = np.array(f.e.s.dynamics.Q)[words]
    assert np.sum(abs(v[charge[:, B] != 0]) ** 2) < 1e-22
    charged = np.sum(abs(v[charge[:, D] == 1]) ** 2, axis=0)
    # In the charge-zero BD block, A must be blank if BD is occupied.
    ids = np.flatnonzero((words[:, A] == 0) & (words[:, B] == 4) & (words[:, D] == 0))
    P = v[ids]
    Q = v[z.swaps[o.EDGES.index(7)][ids]]
    t, s = (1 - 1j) / 2, (1 + 1j) / 2

    def difference(z0):
        return np.sum(
            abs(t * z0 * P + s * Q) ** 2 - abs(s * z0 * P + t * Q) ** 2, axis=0
        )

    occupied = np.sum(abs(P) ** 2 + abs(Q) ** 2, axis=0)
    return charged + occupied - (difference(s) - difference(t))


def reports():
    # Repeat the full pre-guard evolution using complex intervals.
    c.bounds.phase.cache_clear()
    c.bounds.block.cache_clear()
    z, mask, _pos, launch, B, D = prepare()
    ops = [c.pulse(z, layer) for layer in z.layers]
    rows = []
    for v0 in launch.T:
        v = [acb(float(x.real), float(x.imag)) for x in v0]
        for op in ops + ops[:-1]:
            v = op(v)

        def norm(x):
            return x.real * x.real + x.imag * x.imag

        g = sum(norm(v[j]) for j in np.flatnonzero(mask))
        b = sum(norm(v[j]) for j in B)
        d = sum(norm(v[j]) for j in D)
        r = 2 * sum(v[j].conjugate() * v[k] for j, k in zip(B, D, strict=True))
        rows.append([g, b + d, r.real, r.imag, b - d])
    c.bounds.phase.cache_clear()
    c.bounds.block.cache_clear()
    return rows


def actions(n, x, y, z, p):
    r = 1 - p
    left = p * n + r * (n - y) / 4
    right = p * n + r * ((3 * n + y) / 4 - (x - z) / 2)
    return [
        n - x,
        (n - y) / 2,
        (n - y) / 4,
        left,
        right,
        ((1 - p) / 2 + p * p) * (n - y) / 4,
    ]


def certify(rows, raw, monitor):
    g, *moments = zip(*rows, strict=True)
    mean = sum(g) / 8
    n, x, y, z = [sum(col) / (8 * mean) for col in moments]
    radius = (x * x + y * y + z * z).sqrt()
    half = -((n + radius) / (n - radius)).log() / (2 * radius)
    kn = (1 - n).log() - ((n * n - radius * radius) / 4).log() / 2
    kx, ky, kz = [a * half for a in (x, y, z)]
    k = arb.pi() / 4
    s = (k * k + 1 / arb(216) ** 2).sqrt()
    p = (k * s.sin() / s) ** 2
    coeff = [
        kn + kx + kz + ky + (4 * p * ky - 2 * (1 + p) * kz) / (1 - p),
        -kx - kz,
        (-4 * ky + 2 * kz) / (1 - p),
        2 * kz / (1 - p),
    ]
    assert all(a > arb("0.004") for a in coeff)
    assert arb("-0.29") < kz / ky < arb("-0.27")
    speed = abs(ky / (kx * k))
    assert arb("1.27323") < speed < arb("1.27325")

    def modular(m):
        return sum(t * v for t, v in zip(m, (kn, kx, ky, kz), strict=True))

    def encoded(m):
        act = actions(*m, p)
        return sum(
            t * v for t, v in zip((m[0], act[0], act[3], act[4]), coeff, strict=True)
        )

    for j, (q, *m) in enumerate(rows):
        assert abs(modular(m) - encoded(m)) < arb("1e-40")
        for measured, math in (
            (raw, actions(*m, p)),
            (monitor, actions(m[0], 0, 0, m[3], p)),
        ):
            assert (
                max(abs(measured[i, j] - float(a)) for i, a in enumerate(math)) < 2e-13
            )

    # Fix the sharp group, the two auxiliary pair totals and acceptance.
    matrix = arb_mat(
        [
            [1, 1, 1, 1, 0, 0, 0, 0],
            [0, 0, 0, 0, 1, 1, 0, 0],
            [0, 0, 0, 0, 0, 0, 1, 1],
            list(g),
            *map(list, moments),
        ]
    )
    assert abs(matrix.det()) > arb("6e-11")
    axes = {}
    for name, (dx, dy, dz), index in [
        ("held_Y", (0, 1, 0), 1),
        ("held_Z", (0, 0, 1), 0),
        ("fixed_transfer", (0, 1, -1), 1),
        ("fixed_final", (1, 0, 1), 2),
    ]:
        u = matrix.solve(arb_mat([[0]] * 5 + [[dx], [dy], [dz]]))
        scale = u[index, 0]
        direction = [a / scale for a in u.entries()]
        assert max(abs(a) for a in direction) < arb("1.001")
        dm = [arb(0), dx / scale / mean, dy / scale / mean, dz / scale / mean]
        ds = modular(dm)
        theta = actions(*dm, p)
        assert abs(ds) > arb("0.0001")
        v = np.array([float(a) for a in direction])
        measured = raw @ v / float(mean)
        assert max(abs(float(a) - measured[j]) for j, a in enumerate(theta)) < 1e-11
        if name == "held_Y":
            assert abs(theta[3] + theta[4]) < arb("1e-40")
            assert abs(sum(measured[6:])) < 1e-12
            assert max(abs(monitor @ v / float(mean))[:6]) < 1e-12
        if name == "fixed_final":
            assert abs(theta[3]) + abs(theta[4]) < arb("1e-42")
            assert ds > arb("0.00098")
        axes[name] = {
            "direction": list(map(c.val, direction)),
            "X_slope": c.val(dm[1]),
            "Y_Z_slope": list(map(c.val, dm[2:])),
            "entropy_slope": c.val(ds),
            "readout_slopes": list(map(c.val, theta)),
            "next_action_slopes_rad": list(map(c.val, (theta[3] * k, theta[4] * k))),
            "switching_work_radians": np.round(measured[6:], 11).tolist(),
            "C_contrast_per_attempt": c.val(theta[5] * mean / 5),
        }
    return {
        "determinant": c.val(matrix.det()),
        "acceptance": c.val(mean),
        "p": c.val(p),
        "coefficients_N_X_Y_Z": list(map(c.val, (kn, kx, ky, kz))),
        "weights_N_initial_left_right": list(map(c.val, coeff)),
        "imbalance_over_current_coefficient": c.val(kz / ky),
        "boost_speed_times_spacing_over_duration": c.val(speed),
        "axes": axes,
    }


def sample(raw, history, cert):
    # Unobserved failures score zero. C's result comes from the full
    # sector, separate from the two-mode forecast and held D samples.
    direction = np.array(cert["axes"]["held_Y"]["direction"])
    seed = 202612171204
    counts = 1 << 29
    rng = np.random.default_rng(seed)
    rates = [float(raw[5] @ (1 / 8 + s * direction / 10)) for s in (-1, 1)]
    hits = [int(rng.binomial(counts, v)) for v in rates]
    observed = (hits[1] - hits[0]) / counts
    p = cert["p"]
    gain = ((1 - p) / 2 + p * p) / 2
    forecast = -gain * history["observed"]
    exact = cert["axes"]["held_Y"]["C_contrast_per_attempt"]
    assert abs(exact - (rates[1] - rates[0])) < 1e-12
    error = float(np.sqrt(np.log(2e6) / counts))
    assert abs(exact - observed) < error and observed + error < 0
    return {
        "seed": seed,
        "trials_each": counts,
        "hits_minus_plus": hits,
        "observed": observed,
        "forecast_from_previous_D_counts": forecast,
        "uncertainty": error,
        "forecast_uncertainty": gain * history["joint_error"],
    }


def collect():
    history = json.loads(BASE.read_text())
    guard, raw, sharp = sparse()
    with ctx.workprec(208):
        cert = certify(reports(), raw, sharp)
    assert history["manifest"] == f.e.s.stream.PIN
    assert (
        np.max(
            abs(
                np.array(history["certificate"]["direction"])
                - cert["axes"]["held_Y"]["direction"]
            )
        )
        < 1e-11
    )
    return {
        "manifest": history["manifest"],
        "source_sha256": f.e.s.PIN,
        "held_sha256": sha256(BASE.read_bytes()).hexdigest(),
        "new_C_samples": sample(raw, history, cert),
        "columns": ["C", "A", "B", "D", "C pulse", "A pulse", "B pulse", "D pulse"],
        "rows": [
            "initial BD / k",
            "AB / k",
            "A hit",
            "next AC / k",
            "next BD / k",
            "C hit",
            "switch 1",
            "switch 2",
            "switch 3",
        ],
        "guard": np.round(guard, 13).tolist(),
        "free_per_attempt": np.round(raw, 13).tolist(),
        "marked_per_attempt": np.round(sharp, 13).tolist(),
        **cert,
    }


def render():
    return json.dumps(collect(), indent=2) + "\n"


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    path = HERE / "readings.json"
    text = render()
    if cli.parse_args().write:
        path.write_text(text)
    assert path.read_text() == text
    print("Next-pulse and remote C forecasts verified.")
