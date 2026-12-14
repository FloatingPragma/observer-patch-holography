"""Exact stress and spatial spread of the rounded TRIO release."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from ..calibration import invariant, trio

OUT = Path(__file__).with_suffix(".json")
SOURCE = Path(trio.__file__).with_suffix(".json")


def layer(modes, parity):
    """Integer real and imaginary amplitudes. Scale by eight per matching."""
    out = {}
    for sites, amp in modes.items():
        choices = []
        for x in sites:
            y = x + (1 if x % 2 == parity else -1)
            choices.append([(x, 0)] if y in sites else [(x, -1), (y, 1)])
        for row in product(*choices):
            a, b = amp
            for _, s in row:
                if s:
                    a, b = a - s * b, b + s * a
                else:
                    a, b = 2 * a, 2 * b
            address = tuple(j for j, _ in row)
            c, d = out.get(address, (0, 0))
            out[address] = c + a, d + b
    return {x: a for x, a in out.items() if a != (0, 0)}


def measure(modes, taper, norm, parity):
    """Two sign analysers on each triple. Integrate 1, x, x² exactly."""

    @cache
    def overlap(shift):
        lo, hi = max(0, -shift), min(len(taper), len(taper) - shift)
        return tuple(
            sum(taper[k] * taper[k + shift] * (2 * k) ** m for k in range(lo, hi))
            for m in range(3)
        )

    groups = defaultdict(list)
    for sites, (a, b) in modes.items():
        for j in {x - i for x in sites for i in range(3)}:
            ext = tuple(x - j for x in sites if not j <= x <= j + 2)
            if not ext:
                continue
            order = range(3) if j % 2 == parity else (2, 1, 0)
            k = next(
                i for i, r in enumerate(order) if (j + r in sites) == (len(ext) == 2)
            )
            # Amplitudes before division by sqrt(2) and sqrt(8).
            u, v, w, z = (
                (a, b, a - b, b + a),
                (-a, -b, a + b, b - a),
                (0, 0, -2 * a, -2 * b),
            )[k]
            groups[j % 2, ext].append((j, u, v, w, z))
    q = p = d = m1 = m2 = 0
    for (start, _), terms in groups.items():
        sign = 1 if start == parity else -1
        for j, u, v, w, z in terms:
            for h, i, k, r, s in terms:
                a, b, c = overlap((j - h) // 2)
                x = trio.FIRST + j + 1
                first = u * i + v * k
                val = 2 * first + w * r + z * s
                q += a * val
                p += sign * a * val
                d += a * first
                m1 += (a * x + b) * val
                m2 += (a * x * x + 2 * b * x + c) * val
    # Each pair's first sign occurs in two triples. The guard supplies both.
    return tuple(Fraction(x, 4 * norm) for x in (q, p, d, m1, m2))


def separated():
    """Three independent one-marker signals with disjoint cones."""
    u = (1, 1j, -2, 0, 1j)
    modes = {}
    for i, j, k in product((0, 1, 2, 4), repeat=3):
        z = u[i] * u[j] * u[k]
        modes[i, 64 + j, 128 + k] = int(z.real), int(z.imag)
    odds = []
    for t in range(4):
        q, p, d, _, _ = measure(modes, [1], 343 * 64**t, t % 2)
        assert (q, p) == (Fraction(75, 7), Fraction(45, 7))
        odds.append(d)
        modes = layer(modes, t % 2)
    return dict(
        firsts=[trio.FIRST + j for j in (0, 64, 128)],
        Q=str(q),
        P=str(p),
        active=list(map(str, odds)),
        residual=[str(q - 2 * (x + y) - p * p / q) for x, y in zip(odds, odds[1:])],
    )


def read():
    seed = json.loads(SOURCE.read_bytes())
    assert seed == trio.read()
    chart = trio.apparatus(False)
    prefix, parity = invariant.align(chart["priority"])
    assert parity == 0 and len(chart["layers"]) == 7
    taper, modes = trio.prepare()
    taper = [a if i % 2 == 0 else -a for i, a in enumerate(taper)]
    norm = sum(a * a for a in taper) * sum(a * a + b * b for a, b in modes.values())
    rows = []
    for t in range(5):
        rows.append(measure(modes, taper, norm * 64**t, t % 2))
        if t < 4:
            modes = layer(modes, t % 2)
    q, p, d, m1, m2 = zip(*rows, strict=True)
    assert len(set(q)) == len(set(p)) == 1 and q[0] == Fraction(seed["q"])
    q, p = q[0], p[0]
    assert all(b - a == p for a, b in zip(m1, m1[1:]))
    centred = [b - a * a / q for a, b in zip(m1, m2, strict=True)]
    costs = [a + b for a, b in zip(d, d[1:])]
    residual = [q - 2 * x - p * p / q for x in costs]
    assert all(
        centred[i + 2] - 2 * centred[i + 1] + centred[i] == 2 * w
        for i, w in enumerate(residual[:-1])
    )
    return dict(
        release=seed["release"],
        manifest_sha256=seed["manifest_sha256"],
        trio_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        source_sha256=seed["source_sha256"],
        start=chart["sites"][0],
        end=chart["sites"][-1],
        prefix_layers=len(prefix),
        release_counts=[0, 7, 14],
        aligned_layers=[0, 1, 2, 3, 4],
        exact={
            name: list(map(str, series))
            for name, series in zip(
                ("Q", "P", "active", "M1", "M2"), ([q], [p], d, m1, m2), strict=True
            )
        },
        velocity=float(p / q),
        single_mode_forecast=float((q - p * p / q) / 2),
        two_layer_odd_sum=list(map(float, costs)),
        pressure_residual=list(map(float, residual)),
        score_variance=[float(x / q) for x in centred],
        two_sweep_curvature=float((centred[4] - 2 * centred[2] + centred[0]) / (8 * q)),
        separated=separated(),
        matched_metric=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
