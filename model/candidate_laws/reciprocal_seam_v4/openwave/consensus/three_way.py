"""Recover the bounded sweep action from signed ports on three distinct holders."""

from hashlib import sha256
import json
from math import log, sqrt, tau

import numpy as np
from scipy.linalg import expm

from ...research.free_records.box import cli
from . import lapse as l

N = 2**27
SEED = 2026121361
# Four ports and an independent 10-count address on each of three inputs.
RADIUS = sqrt(log(2 * 12 * 15 / 0.01) / (2 * N)) + 1e-10


def blocks(s):
    """Two neutral-swap parities of the six arrangements."""
    eye = np.eye(6)
    one = np.array(
        [
            s.words.index(r)
            for r in (
                s.initial,
                (s.initial[-1], *s.initial[:-1]),
                (*s.initial[1:], s.initial[0]),
            )
        ]
    )
    two = [s.words.index(tuple({4: 0, 0: 4, 5: 5}[a] for a in s.words[i])) for i in one]
    return one, [(eye[:, one] + z * eye[:, two]) / sqrt(2) for z in (1, -1)]


def infer(lines, bases, u):
    """Three distinct frequencies per sign fix every conserved reading per sign."""
    columns, coefficients = [], []
    k = np.zeros_like(u)
    for b, key in zip(bases, ("even_phase", "odd_phase"), strict=True):
        z = b.T @ u @ b
        t = np.array(lines[key])
        a = np.linalg.solve(
            np.column_stack([np.ones(3), np.cos(t), -np.sin(t)]), t - t[0]
        )
        coefficients.append(a.tolist())
        terms = [(z + z.conj().T) / 2, (z - z.conj().T) / 2j]
        r = (a[0] + t[0]) * np.eye(3, dtype=complex)
        for op, c in zip(terms, a[1:], strict=True):
            v = op[np.triu_indices(3, 1)]
            columns.append(np.r_[v.real, v.imag])
            r += c * op
        k += b @ r @ b.T
    assert np.linalg.norm(expm(-1j * k) - u, 2) < 1e-12
    m = np.array(columns).T
    return k, coefficients, float(np.linalg.det(m.T @ m))


def panel(data, lines, archive, rng):
    s, _ = l.launch_floor.setup(data)
    order, bases = blocks(s)
    h, u, _ = l.visits(s)
    k, coeffs, det = infer(lines, bases, u)
    t = np.sort(lines["even_phase"] + lines["odd_phase"])
    # Weyl bounds on both visits, including their idle electric terms.
    window = [2 * min(s.electric), 2 * (max(s.electric) + 2 * l.RATE)]
    assert window[1] - window[0] < tau and window[0] < t[0] < t[-1] < window[1]
    p, _, _ = l.filtered(s, np.array(archive["weights"]))
    lower = [i for i, w in enumerate(s.words) if w[0] == 5]
    e = np.eye(6)
    j = int(order[1])
    assert all(x[0, j] == 0 for x in h)

    def draw(prob):
        return int(rng.binomial(N, round(float(prob), 12)))

    def measure(v):
        def price(op):
            return float(np.vdot(v, op @ v).real)

        out = np.linalg.matrix_power(expm(-1j * k), 5) @ v
        expected = float(np.sum(abs(out[lower]) ** 2))
        # Simulate the detector separately using whole visits.
        y = v.copy()
        for _ in range(5):
            for layer in s.layers:
                y = expm(-1j * s._generator(layer)) @ y
        yes = draw(sum(abs(y[lower]) ** 2))
        assert abs(yes / N - expected) <= RADIUS
        # On this family both signs have equal probability exactly.
        seen = (lines["odd_phase"][0] - float(t[0])) / 2
        allowance = 0.0
        ports = []
        for b, c in zip(bases, coeffs, strict=True):
            x = b.T @ v
            assert abs(np.vdot(x, x) - 0.5) < 1e-13
            a = 2 * np.vdot(x, b.T @ u @ b @ x)
            samples = [draw((1 + r) / 2) for r in (a.real, a.imag)]
            ports.append(samples)
            seen += 0.5 * (
                c[0] + c[1] * (2 * samples[0] / N - 1) + c[2] * (2 * samples[1] / N - 1)
            )
            allowance += (abs(c[1]) + abs(c[2])) * RADIUS
        allowance += 1e-8
        actual = price(k) - float(t[0])
        assert abs(seen - actual) <= allowance
        return dict(
            ports=ports,
            sweep_excess=[seen - allowance, seen + allowance],
            source_excess=actual,
            conserved_duration=2 * price(p),
            lower_A_10=expected,
            yes_A_10=yes,
        )

    sharp, plus, minus = [
        measure(v)
        for v in (e[0], (e[0] + 1j * e[j]) / sqrt(2), (e[0] - 1j * e[j]) / sqrt(2))
    ]
    assert abs(plus["conserved_duration"] - minus["conserved_duration"]) > 0.448
    assert abs(plus["lower_A_10"] - minus["lower_A_10"]) > 0.028
    return dict(
        order=order.tolist(),
        envelope=list(map(float, window)),
        gram_determinant=det,
        coefficients=coeffs,
        sharp=sharp,
        plus=plus,
        minus=minus,
    )


def read(mounted=False):
    paths = [
        l.ROOT / q
        for q in (
            "slice202/long_13952.json",
            "rest_reference/beat.json",
            "consensus/lapse.json",
        )
    ]
    raw = [p.read_bytes() for p in paths]
    source, beat, bank = map(json.loads, raw)
    hashes = {p.name: sha256(v).hexdigest() for p, v in zip(paths, raw, strict=True)}
    for path in paths[:2]:
        assert bank["inputs"][path.name] == hashes[path.name]
    pin = bank["level_202_manifest"]
    assert pin == beat["manifest_sha256"] == source["manifest_sha256"]
    for path in [l.ROOT / "slice202/receipts/level202-r13952"] + (
        [l.launch_floor.guide.MOUNT] if mounted else []
    ):
        assert sha256((path / "manifest.json").read_bytes()).hexdigest() == pin
    rng = np.random.default_rng(SEED)
    return dict(
        release=bank["release"],
        manifest_sha256=pin,
        inputs=hashes,
        trials=N,
        seed=SEED,
        frequency_radius=RADIUS,
        matched_counts_per_sweep=2,
        issuers=sum(g["count"] for g in bank["groups"].values()),
        panels={
            k: panel(d, beat["panels"][k], bank["panels"][k], rng)
            for k, d in sorted(source["panels"].items())
        },
        absolute_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
