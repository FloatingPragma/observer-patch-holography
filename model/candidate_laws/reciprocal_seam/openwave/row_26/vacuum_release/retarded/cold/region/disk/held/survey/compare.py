"""Exterior completed-hold records and the area budget they would have to meet."""

import argparse
import json
from pathlib import Path
from math import pi, sqrt

import numpy as np
from scipy.integrate import quad

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.held.loop import (
    program as h,
)

HERE = Path(__file__).parent
STATIONS = np.arange(8, 17)
OFFSETS = [(1, 0), (-1, 0), (-1, 2), (1, -2), (2, 0)]
WINDOW = 12


def routes():
    # For each copy translate the second tag inventory and every audited
    # access path by the station address. Completed charged laps only.
    def support(words):
        return (
            {p for item in words for edge in h.word(item) for p in edge}
            | set(h.STAR)
            | {h.PARK}
        )

    source = support([pulse for _, pulse in h.slots(h.UNIT, 1)])
    station = support([{h.ORIGIN: 1}, {h.ORIGIN: -1}])
    for j in STATIONS:
        assert not source.intersection({(x + 3 * j, y) for x, y in station})
    sizes = []
    for sign in (1, -1):
        pulse = {h.ORIGIN: sign}
        sizes.append(h.audit(pulse)["swaps"])
        assert h.audit(pulse, parked=True)["work"] == "0"
        assert h.audit(pulse, retrace=True)["work"] == "0"
    return sizes


def pilot(k, arm, polarity):
    """Integer z and B numerators. The denominator at record n is 9**n."""
    side = 56
    z = np.zeros((side, side), np.int64)
    z[k, 0] = polarity
    F = np.zeros_like(z)
    for p, v in h.lap(h.UNIT).items():
        F[p] = arm * v
    flux = 3 * F
    result = []
    for n in range(1, WINDOW + 1):
        lap = 6 * z - sum(np.roll(z, d, axis=(0, 1)) for d in h.U)
        flux = 9 * flux - 3 * lap
        assert np.all(flux % 3 == 0)
        z = 9 * z + flux // 3 - 9**n * F
        if n < k:
            assert flux[0, 0] == 18 * 9**n * arm
        result.append([int(flux[k + x, y]) for x, y in OFFSETS])
    return np.array(result).T


def pulses():
    responses = []
    for k in STATIONS:
        for sign in (-1, 0, 1):
            plus = pilot(k, sign, 1)
            minus = pilot(k, sign, -1)
            np.testing.assert_array_equal(plus, -minus)
            responses.append(plus)
    raw = responses[0]
    for x in responses:
        np.testing.assert_array_equal(raw, x)
    # Reciprocal orientations and pulses moved one pitch farther.
    np.testing.assert_array_equal(raw[[0, 2]], raw[[1, 3]])
    return dict(
        first_nonzero=(np.argmax(raw != 0, axis=1) + 1).tolist(),
        offsets=OFFSETS,
        numerators=raw.tolist(),
        settings=2 * len(responses),
    )


def hand(n):
    """Two opposed unit kicks on an active tag, both signs vs retrace."""
    u = np.pi * np.arange(n) / n
    x, y = u[:, None], u[None, :]
    lam = 4 * (np.sin(x) ** 2 + np.sin(y) ** 2 + np.sin(x - y) ** 2).ravel()[1:]
    omega = np.sqrt(lam * (1 - lam / 36))
    angles = 2 * np.arcsin(np.sqrt(lam) / 6)
    power = lam / (36 * omega * n * n)
    results = []
    for lag in [1, 2]:
        rot = np.exp(-1j * lag * angles)
        # Active displacement after the final kick and its Weyl phase.
        residual = np.sqrt(power) * (rot - 1)
        value = np.exp(
            -np.vdot(residual, residual).real / 2 + 1j * np.dot(power, rot.imag)
        )
        results.append(
            dict(lag=lag, phase=float(np.angle(value)), visibility=float(abs(value)))
        )
    return results


def analyzer(n, k, lag):
    """Explicit coherent arms. Keep the parked tag, both lap signs, and retrace."""
    x, y = np.meshgrid(
        2 * np.pi * np.arange(n) / n, 2 * np.pi * np.arange(n) / n, indexing="ij"
    )
    x, y = (v.ravel()[1:] for v in (x, y))
    lam = 4 * (np.sin(x / 2) ** 2 + np.sin(y / 2) ** 2 + np.sin((x - y) / 2) ** 2)
    amp = np.sqrt(lam / (36 * np.sqrt(lam * (1 - lam / 36)))) / n
    rot = np.exp(-2j * np.arcsin(np.sqrt(lam) / 6))
    lap = amp * np.exp(-1j * k * x)
    split = lap * (np.exp(-1j * (5 * x + y)) - np.exp(-6j * x)) / lam
    fixed = (2 + 1 / n**2) / 3

    def trajectory(sign, kick):
        drive = -sign * lam * amp
        a = drive / (1 - rot)
        phase = 0.0

        def add(pulse):
            nonlocal a, phase
            phase += np.sum((pulse * a.conj()).imag)
            a = a + pulse

        add(kick)
        for _ in range(lag):
            a *= rot
            add(drive)
        add(-kick)
        return a, phase

    readings = []
    for arm in (0, -1, 1):
        b, q = trajectory(arm, split)

        def overlap(polarity):
            a, p = trajectory(arm, polarity * lap)
            phase = p - q + lag * fixed / 108 + np.sum((a * b.conj()).imag)
            return np.exp(-np.sum(abs(a - b) ** 2) / 2 + 1j * phase)

        values = [overlap(p) for p in (0, 1, -1)]
        readings.append(values)
    np.testing.assert_allclose(readings[1:], [readings[0]] * 2, rtol=0, atol=1e-13)
    idle, plus, minus = readings[0]
    joint = plus * minus / idle**2
    assert abs(np.angle(joint)) < np.pi / 2
    return dict(
        address=k,
        lag=lag,
        retrace_plus_minus=[[(1 + z.real) / 2, (1 + z.imag) / 2] for z in readings[0]],
        phase=np.angle(joint) / 2,
        visibility=np.sqrt(abs(joint)),
    )


def area_radius(k):
    # The oblique lattice disk extends to 2k/√3 on either axial coordinate.
    count = sum(
        i * i + i * j + j * j <= k * k
        for i in range(-2 * k, 2 * k + 1)
        for j in range(-2 * k, 2 * k + 1)
    )
    return sqrt(count * sqrt(3) / (2 * pi))


def geometry(a, b, mu, sign, shift=0, offset=0):
    """Analytic comparison fixtures with the same spatial annulus.
    sign=+1 gives a lapse rising with R, -1 gives conformal cancellation.
    Integrate the optical records and volume independently.
    """

    def records(R):
        w = shift * R**2 / b
        # sign=-1 includes a constant radial relabeling +mu.
        w += mu * (1 - sign) / 2
        h = mu / R + 2 * shift * R / b
        phi = -sign * mu / R + offset
        return w, h, h - phi, w / R - phi

    def integrate(f):
        return quad(f, a, b, epsabs=1e-9)[0]

    x, y = records(a), records(b)
    area = integrate(lambda r: r * r * records(r)[1] + 2 * r * records(r)[0]) - (
        b * b * y[0] - a * a * x[0]
    )
    optics = integrate(lambda r: r * r * (records(r)[2] + 2 * records(r)[3])) - (
        b**3 * y[3] - a**3 * x[3]
    )
    gravity = integrate(lambda r: -sign * mu * r)
    return dict(area=area, light=optics, release=gravity)


def estimate(period):
    data = json.loads((HERE.parent / "smooth.json").read_text())[str(period)]
    row = data["readings"]["1"]
    a, b = map(area_radius, row["cuts"])
    sa, sb = (pi * sqrt(6) * row[k]["scaled_entropy"] for k in ("small", "large"))
    D = b * sb - a * sa
    target = D / (8 * pi)  # eta times required geometric integral
    mu = 2 * target / (b**2 - a**2)
    out = dict(
        period=period,
        radii=[a, b],
        entropy=[sa, sb],
        D=D,
        eta_area=target,
        eta_mass_length=mu,
        min_entropy_error=D / (a + b),
        eta_min_optical_max=target / (2 * b**3),
        eta_min_outward_max=4 * target / (b**4 - a**4),
    )
    # A finite list of clock readings does not fix the lapse in between.
    # A piecewise polynomial C¹ conformal control vanishes, with its derivative, at each cut.
    radii = list(map(area_radius, STATIONS))

    def bump(x):
        return 16 * x**2 * (1 - x) ** 2

    def deriv(x):
        return 32 * x * (1 - x) * (1 - 2 * x)

    hidden = 0
    signed = 0
    for lo, hi in zip(radii, radii[1:]):
        hidden += quad(lambda r: 3 * r * r * bump((r - lo) / (hi - lo)), lo, hi)[0]
        signed += quad(
            lambda r: -(r**3) * deriv((r - lo) / (hi - lo)) / (hi - lo), lo, hi
        )[0]
    np.testing.assert_allclose(hidden, signed, rtol=1e-12)
    out.update(
        eta_hidden_peak=target / hidden,
        inward=geometry(a, b, mu, 1),
        hidden=geometry(a, b, mu, -1),
        moved=geometry(a, b, mu, 1, 0.17, -0.07),
    )
    return out


def run():
    return dict(
        stations=STATIONS.tolist(),
        station_lap_swaps=routes(),
        pulse=pulses(),
        calibration=hand(384),
        analyzer=[analyzer(384, k, lag) for lag in (1, 2) for k in (8, 16)],
        surveys=[estimate(i) for i in (192, 384)],
    )


def verify(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            verify(a[k], b[k])
    elif isinstance(a, (tuple, list)):
        for x, y in zip(a, b, strict=True):
            verify(x, y)
    elif isinstance(a, float):
        np.testing.assert_allclose(a, b, atol=2e-10, rtol=1e-12)
    else:
        assert a == b


if __name__ == "__main__":
    tool = argparse.ArgumentParser()
    tool.add_argument("--verify", action="store_true")
    results = run()
    path = HERE / "readings.json"
    if tool.parse_args().verify:
        verify(results, json.loads(path.read_text()))
    else:
        path.write_text(json.dumps(results, indent=2) + "\n")
