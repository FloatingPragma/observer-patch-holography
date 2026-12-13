"""Finite charge wave, including both reflecting ends and the current across a cut."""

from math import asin, cos, hypot, pi, sin, sqrt

import numpy as np

from ...research.free_records.box import cli
from . import neutral_clock as neutral, waves


def boundary(d):
    """The two wall forms after removing the common interior phase."""
    g = pi / 4
    w = hypot(g, d)
    b = cos(w) + 1j * d * sin(w) / w
    t = 1j * g * sin(w) / w
    p = abs(t) ** 2
    lft = np.exp(1j * (g + d)) - b
    rgt = np.exp(1j * (g - d)) - b.conjugate()
    left = p * np.eye(2) - np.array(
        [[2 * (lft * b).real, lft * t], [(lft * t).conjugate(), 0]]
    )
    right = p * np.eye(2) - np.array(
        [[0, (rgt * t).conjugate()], [rgt * t, 2 * (rgt * b.conjugate()).real]]
    )
    return p, 4 * b.imag**2, left, right


def stiffness(parts, cells):
    p, mu2, left, right = parts
    diff = np.diff(np.eye(cells), axis=0)
    k = np.kron(mu2 * np.eye(cells) + p * diff.T @ diff, np.eye(2, dtype=complex))
    k[:2, :2] += left
    k[-2:, -2:] += right
    return k


def ports(x):
    # All signs include the staggered carrier. Each entry uses a fresh release.
    return dict(
        sharp=(abs(x) ** 2).tolist(),
        between=(abs(x[2:] - x[:-2]) ** 2 / 2).tolist(),
        ends=[
            [float(abs(a - u * b) ** 2 / 2) for u in (1, 1j)]
            for a, b in (x[:2], x[-2:])
        ],
    )


def infer(parts, records):
    p, mu2, left, right = parts
    out = mu2 + 2 * p * sum(records["between"])
    for a, pair, wall in zip((0, -2), records["ends"], (left, right), strict=True):
        v, w = records["sharp"][a], records["sharp"][a + 1]
        h = (v + w) / 2
        coherence = (h - pair[0]) + 1j * (pair[1] - h)
        out += wall[0, 0] * v + wall[1, 1] * w + 2 * (wall[0, 1] * coherence).real
    return float(out.real)


def pulse(t, a):
    """Each row of the time difference defines one terminal projection."""
    x = np.eye(10)[3]
    y = t @ x
    diff = (t - t.conj().T) / (2j)
    weights = np.sum(abs(diff) ** 2, axis=1)
    project = diff / np.sqrt(weights[:, None])

    def stop(q):
        yes = abs(project @ q) ** 2
        return dict(
            sharp=(abs(q) ** 2).tolist(),
            yes=yes.tolist(),
            density=(weights * yes).reshape(-1, 2).sum(axis=1).tolist(),
        )

    before, after = stop(x), stop(y)
    cut = slice(4, None)
    delta = sum(after["density"][2:]) - sum(before["density"][2:])
    # Compare one cut using just the two sites involved in the second visit.
    # The carrier sign is constant inside a cell and commutes with the first.
    u = a @ diff
    factor = float(np.linalg.norm(u[4]) ** 2)
    right = float(abs((u @ x)[4]) ** 2)
    return dict(
        holder=waves.PATH[3],
        weights=weights.tolist(),
        before=before,
        after=after,
        action_to_right=delta,
        charge_arrival=sum(after["sharp"][cut]),
        right_weight_before=factor,
        right_yes_before=right / factor,
        right_port_before=right,
        right_port_after=float(weights[4] * after["yes"][4]),
    )


def panel(links, f):
    s, ix, external = waves.short.alternating(links, f, waves.PATH)
    a, b = neutral.layers(s, ix)
    signs = np.repeat((-1.0) ** np.arange(5), 2)
    frame = np.exp(2j * (pi / 4 + np.mean(s.electric)))
    t = frame * signs[:, None] * (b @ a) * signs[None, :]
    parts = boundary(0 if f is None else (6 * f + 9) / 216)
    p, mu2, left, right = parts
    k = stiffness(parts, 5)
    np.testing.assert_allclose(k, 2 * np.eye(10) - t - t.conj().T, rtol=0, atol=2e-15)
    values, modes = np.linalg.eigh(k)
    v = modes[:, 0]
    first = ports(v)
    cost = infer(parts, first)
    assert abs(cost - values[0]) < 5e-15
    # Measure the same sharp profile after dephasing the launch.
    mark = abs(v) ** 2
    marked = abs(t) ** 2 @ mark
    # Direct propagation uses the registered matrices in physical path order.
    x = signs * v
    samples = []
    for n in range(33):
        if n in (1, 2, 7, 32):
            samples.append(dict(count=n, sharp=(abs(x) ** 2).tolist()))
            np.testing.assert_allclose(abs(x) ** 2, mark, atol=1e-13, rtol=0)
        x = (a if n % 2 == 0 else b) @ x

    # The three rays of the original dispersion comparison at zero pitch.
    overlap = []
    for ray in waves.short.PROBES:
        wave = np.tile(ray, 5) / sqrt(5)
        overlap.append(float(abs(np.vdot(v, wave)) ** 2))
    # The equal-price upper has an exact zero on the alternating difference.
    if f is None:
        assert abs(cost) < 1e-14
        cost = 0.0
    return dict(
        f=f,
        exterior=external,
        transfer=p,
        interior_gap=2 * asin(sqrt(mu2) / 2),
        end_eigenvalues=[np.linalg.eigvalsh(z).tolist() for z in (left, right)],
        ports=first,
        cost=cost,
        angle=2 * asin(sqrt(cost) / 2),
        marked_cost=float(k.diagonal().real @ mark),
        marked_count_two=marked.tolist(),
        stops=samples,
        zero_pitch_overlap=overlap,
        pulse=pulse(t, a),
    )


def read(mounted=False):
    links = waves.wiring(mounted)
    return dict(
        release=waves.step.s.RELEASE,
        level=4,
        seed=waves.step.s.SEED,
        manifest_sha256=waves.step.PIN,
        archive_sha256=waves.step.DIGEST,
        holders=list(waves.PATH),
        counts_per_sweep=2,
        panels=[panel(links, f) for f in (-1, 0, -2, -3, None)],
        proper_time=None,
        rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
