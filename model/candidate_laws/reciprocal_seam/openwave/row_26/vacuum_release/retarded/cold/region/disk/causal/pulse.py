"""Free propagation inside two silent collars. Thermal entropy vs local sign tests."""

import argparse
from fractions import Fraction
import json
from math import log, pi, sqrt
from pathlib import Path
import numpy as np
from scipy.special import ndtr
from flint import arb, arb_mat, ctx

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk import (
    read as disk,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.held.loop import (
    program as loop,
)

HERE = Path(__file__).parent
CUTS = (8, 16)


def evolve(z, ages):
    """Raw displacements with their exact finite support."""
    h = arb(1) / 3 if isinstance(z[0, 0], arb) else Fraction(1, 3)
    B = {}
    result = []
    for _ in range(ages + 1):
        result.append((z, B))
        B = loop.add((1, B), (-h, loop.lap(z)))
        z = loop.add((1, z), (h, B))
    return result


def integer():
    launch = loop.audit(loop.UNIT)
    assert launch["swaps"] == loop.audit(loop.UNIT, retrace=True)["swaps"]
    trajectory = evolve({(0, 0): Fraction(1)}, 8)
    for z, B in trajectory:
        E = loop.boundary(z)
        W = loop.dot(E, E) + loop.dot(B, B) - loop.dot(E, loop.boundary(B)) / 3
        assert W == 6
    assert all((8, 0) not in b for _, b in trajectory[:-1])
    hit = trajectory[-1][1][8, 0]
    assert hit == Fraction(1, 3 * 9**7)
    return dict(
        swaps=launch["swaps"], work="1/18", first_rim_flux=str(hit), first_age=8
    )


def inputs():
    profiles = []
    for name, cutoff, stop in (("one", 1, 6), ("smooth", 5, 2)):
        groups = disk.axes(cutoff)
        p = disk.packet(groups, cutoff, 4)
        z = {
            x: v * arb(18).sqrt()
            for group, v in zip(groups, p, strict=True)
            for x in group
            if v != 0
        }
        if cutoff == 1:
            z = {(0, 0): arb(1)}
        for t, (Z, B) in enumerate(evolve(z, stop)):
            assert sum(B.values(), arb(0)).contains(0)
            # Include one collar for all measured weights.
            reach = max(disk.radius2(*x) for x in set(Z) | set(B))
            assert sqrt(reach) + 1 < 8
            profiles.append((name, t, Z, B))
    return profiles


def information(snr2):
    p = ndtr(sqrt(snr2))
    return log(2) + p * log(p) + (1 - p) * log(1 - p)


def local(n, profiles):
    u = np.arange(n) * pi / n
    x, y = u[:, None], u[None, :]
    lam = 4 * (np.sin(x) ** 2 + np.sin(y) ** 2 + np.sin(x - y) ** 2)
    Y = np.sqrt(lam / (1 - lam / 36)) / 2

    def modes(row):
        z = np.zeros((n, n))
        for i, b in row.items():
            z[i] = float(b) / sqrt(18)
        return np.fft.fft2(z, norm="ortho")

    output = []
    for name, t, Z, B in profiles:
        z, b = modes(Z), modes(B)
        q = z - b / 6
        A = lam * abs(z) ** 2
        T = abs(b) ** 2
        signal = np.maximum(A.sum(), T.sum())
        channel = "electric" if A.sum() >= T.sum() else "flux"
        variance = np.sum(Y * (A if channel == "electric" else T))
        score = signal / sqrt(variance)
        quadratic = lam * abs(q) ** 2 + (1 - lam / 36) * T
        work = quadratic.sum() / 6
        full_variance = np.sum(quadratic * np.sqrt(lam * (1 - lam / 36)) / 2)
        output.append(
            dict(
                profile=name,
                age=t,
                work=work,
                channel=channel,
                signal=signal,
                variance=variance,
                sign_information=information(signal**2 / variance),
                tail_blank=2 * ndtr(-1.0),
                tail_occupied=ndtr(score - 1) + ndtr(-score - 1),
                sign_lower=information(2 * work / sqrt(3)),
                full_gaussian=quadratic.sum() ** 2 / (2 * full_variance),
            )
        )
    return output


def entropies(n, profiles):
    kernels = disk.kernels(n, 16)
    out = []
    for radius in CUTS:
        rings = disk.axes(radius)
        X, Y = disk.blocks(rings, kernels)

        def value(row, p):
            return row.get(p, arb(0)) / arb(18).sqrt()

        Q = arb_mat(
            [
                [value(z, o[0]) - value(b, o[0]) / 6 for _, _, z, b in profiles]
                for o in rings
            ]
        )
        P = arb_mat(
            [
                [sum(value(b, p) for p in o) for _, _, z, b in profiles]
                for o in rings[:-1]
            ]
        )
        X, Y, Q = disk.local(X, Y, Q)
        values = disk.slope(X, Y, Q, P)
        assert all(v.rel_accuracy_bits() > 80 for v in values)
        r = sqrt(sum(map(len, rings)) * sqrt(3) / (2 * pi))
        out.append((r, np.array([float(v) for v in values])))
    return out


def trial(n):
    profiles = inputs()
    records = local(n, profiles)
    (a, A), (b, B) = entropies(n, profiles)
    init = {}
    for row, x, y in zip(records, A, B, strict=True):
        i, j = init.setdefault(row["profile"], (x, y))
        row.update(
            inner=x,
            outer=y,
            minimum_residual=(b * y - a * x) / (a + b),
            minimum_sign_at_half=(b - a) * row["sign_information"] / (2 * (b + a)),
            energy_ratio=(b * y - a * x)
            / ((b * b - a * a) * pi * sqrt(6) * row["work"]),
            time_mismatch=(b * (y - j) - a * (x - i)) / (a + b),
        )
    return dict(period=n, radii=[a, b], records=records)


def run():
    with ctx.workdps(140):
        return dict(launch=integer(), charts=[trial(n) for n in (192, 384)])


def verify(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for key in a:
            verify(a[key], b[key])
    elif isinstance(a, list):
        for x, y in zip(a, b, strict=True):
            verify(x, y)
    elif isinstance(a, float):
        np.testing.assert_allclose(a, b, rtol=1e-10, atol=1e-13)
    else:
        assert a == b


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    result = run()
    out = HERE / "readings.json"
    if p.parse_args().verify:
        verify(result, json.loads(out.read_text()))
    else:
        out.write_text(json.dumps(result, indent=2) + "\n")
