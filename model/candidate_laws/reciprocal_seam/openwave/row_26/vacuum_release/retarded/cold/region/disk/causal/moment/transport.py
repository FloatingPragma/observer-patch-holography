"""Measure a corrected energy moment using only local currents and past streams."""

import argparse
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
AXES = ((1, 0), (0, 1), (1, -1))
C = 1 / sqrt(6)
K = 18


def coords(n):
    x, y = np.indices((n, n))
    return [(v + n // 2) % n - n // 2 for v in (x, y)]


def radius(n):
    x, y = coords(n)
    return x * x + x * y + y * y


def sector(n):
    # λ, |grad λ|² and squared group speed from the time recurrence.
    u, v = (x * (2 * pi / n) for x in coords(n))
    lam = 4 * (np.sin(u / 2) ** 2 + np.sin(v / 2) ** 2 + np.sin((u - v) / 2) ** 2)
    a, b = np.sin(u) + np.sin(u - v), np.sin(v) - np.sin(u - v)
    grad = 4 * (a * a + a * b + b * b)
    speed = np.divide(
        grad, 36 * lam * (1 - lam / 36), where=lam != 0, out=np.zeros_like(lam)
    )
    product = np.sin(u / 2) ** 2 * np.sin(v / 2) ** 2 * np.sin((u - v) / 2) ** 2
    np.testing.assert_allclose(
        grad, 6 * lam - 3 * lam**2 / 4 + 16 * product, atol=5e-14, rtol=0
    )
    assert np.all(speed <= C * C + 1e-14)
    return lam, grad, speed


def adjacent(v, d):
    return np.roll(v, (-d[0], -d[1]), (0, 1))


def lap(v):
    return 6 * v - sum(adjacent(v, d) + np.roll(v, d, (0, 1)) for d in AXES)


def signals(z, B):
    following = B - lap(z) / 3
    y = z + following / 3
    store = B * following
    current = []
    for d in AXES:
        e = adjacent(z, d) - z
        store += (e * e + np.roll(e * e, d, (0, 1))) / 2
        current.append(
            -(following + adjacent(following, d)) * (e + adjacent(y, d) - y) / 648
        )
    return y, following, store / 108, current


def mode_power(x):
    return abs(np.fft.fft2(x, norm="ortho")) ** 2


def run_path(start, steps):
    n = len(start)
    lam, grad, speed = sector(n)
    R = radius(n)
    work = mode_power(start) * lam / 108
    rate = np.sum(work * speed)
    roughness = np.sum(lap(start) ** 2) / (108 * work.sum())
    fractional_loss = 1 - 6 * rate / work.sum()
    assert 7 * roughness / 72 <= fractional_loss <= 7 * roughness / 54
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    phase_rate = np.sum(work * speed / np.sinc(theta / pi))
    L = lam * (1 - 3 * speed)
    z = start
    B = np.zeros_like(z)
    U = np.zeros_like(z)
    boundary = []
    for age in range(steps + 1):
        y, P, energy, flows = signals(z, B)
        dI = sum(
            np.sum((adjacent(R, d) - R) * flow)
            for d, flow in zip(AXES, flows, strict=True)
        )
        change = sum(
            np.roll(flow, d, (0, 1)) - flow for d, flow in zip(AXES, flows, strict=True)
        )
        np.testing.assert_allclose(P, lap(U - z / 3), atol=2e-13, rtol=0)
        np.testing.assert_allclose(
            signals(y, P)[2] - energy, change, atol=2e-13, rtol=0
        )
        np.testing.assert_allclose(energy.sum(), work.sum(), atol=2e-13, rtol=0)
        # The contour of the bare moment follows the local boundary currents.
        bare = np.sum(R * energy)
        if age == 0:
            before = initial = bare
            accumulated = 0.0
        np.testing.assert_allclose(initial + accumulated, bare, atol=1e-11, rtol=1e-12)
        A = mode_power(U)
        correction = np.sum(L * (1 - lam / 18) * A) / 36
        cost = sum(np.sum((adjacent(U, d) - U) ** 2) for d in AXES) / 72
        assert 15 * cost / 16 - 1e-13 <= correction <= 25 * cost / 21 + 1e-13
        centred = accumulated + correction
        if age:
            centred -= boundary[-1]["next_flow"] / 2
        np.testing.assert_allclose(centred, age**2 * rate, atol=1e-11, rtol=1e-12)
        # At fixed age, test a one-slot clock made of opposite unit kicks.
        # A symmetric hidden source changes visibility but not phase.
        loss = 2 * np.sin((P - B) / (2 * K)) ** 2
        boundary.append(
            dict(
                age=age,
                bare_change=bare - initial,
                centred_change=(bare + before) / 2 - initial,
                next_flow=dI,
                flux_term=correction,
                seam_only_bounds=[
                    centred - correction + 15 * cost / 16,
                    centred - correction + 25 * cost / 21,
                ],
                corrected_change=centred,
                phase_weighted_change=age**2 * phase_rate,
                largest_visibility_slope=loss.max(),
            )
        )
        before = bare
        accumulated += dI
        U = U - z / 3
        z, B = y, P
    return dict(
        work=work.sum(),
        roughness=roughness,
        fractional_loss=fractional_loss,
        initial=initial,
        rate=rate,
        phase_rate=phase_rate,
        records=boundary,
    )


def compare(n):
    # Compute all work and current predictions before loading entropy values.
    radius2 = radius(n)
    profiles = dict(
        one=(radius2 == 0).astype(float),
        smooth=sqrt(K) * np.maximum(0, 1 - radius2 / 25) ** 3.5,
    )
    panel = {
        name: run_path(profile, 6 if name == "one" else 2)
        for name, profile in profiles.items()
    }
    parent = json.loads((HERE.parent / "readings.json").read_text())
    (chart,) = [c for c in parent["charts"] if c["period"] == n]
    r = np.array(chart["radii"])
    for name, table in panel.items():
        records = [row for row in chart["records"] if row["profile"] == name]
        base = np.array([records[0][k] for k in ("inner", "outer")])
        for item, row in zip(table["records"], records, strict=True):
            assert item["age"] == row["age"]
            np.testing.assert_allclose(table["work"], row["work"], atol=2e-14, rtol=0)
            if item["age"] == 0:
                continue
            s = np.array([row[k] for k in ("inner", "outer")])
            expected = item["corrected_change"]
            measured = (base - s) * r * C / pi
            eta_volume = (s - base) * r / 2
            item.update(
                estimated_from_disks=measured.tolist(),
                fraction_of_current=(measured / expected).tolist(),
                cross_cut_fraction=(measured[1] - measured[0]) / expected,
                eta_volume_required=eta_volume.tolist(),
                eta_rate_lower=np.max(abs(eta_volume)) / (4 * pi * r[0] ** 3),
            )
    return dict(period=n, profiles=panel)


def run():
    return [compare(192), compare(384)]


def verify(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for key in a:
            verify(a[key], b[key])
    elif isinstance(a, list):
        for x, y in zip(a, b, strict=True):
            verify(x, y)
    else:
        np.testing.assert_allclose(a, b, rtol=2e-9, atol=2e-12)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    out = HERE / "readings.json"
    data = run()
    if parser.parse_args().verify:
        verify(data, json.loads(out.read_text()))
    else:
        out.write_text(json.dumps(data, indent=2) + "\n")
