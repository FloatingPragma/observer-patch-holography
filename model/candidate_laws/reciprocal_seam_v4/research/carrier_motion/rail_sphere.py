"""Recover a surveyed ball from angular return records. Supplied instrument controls."""

import json

from mpmath import mp

from .rail_radial import decode, peel, readout

NAMES = ("monopole", "dipole", "standard")


def send(diagonal, gamma, launch, count):
    """Independent symmetric propagation. Arrays in centre-to-screen order."""
    y = list(launch)
    prev = [0] * len(y)
    rec = []
    for _ in range(count):
        rec.append(y[-1])
        z = [0, *y, 0]
        prev, y = (
            y,
            [
                d * u + gamma * (z[j] + z[j + 2]) - prev[j]
                for j, (d, u) in enumerate(zip(diagonal, y, strict=True))
            ],
        )
    return rec


def infer(traces, delta, mu, n, eps):
    """Only monopole, one dipole, standard, observer interval, gain and count."""
    if min(delta, mu) <= 0 or n < 2:
        raise ValueError("positive clock interval, frequency and two depths required")
    curves = {}
    squares = []
    for label in NAMES:
        d, k = peel(traces[label], n)
        curves[label] = d[::-1]
        squares.extend(k)
    gamma = mp.sqrt(squares[0])
    if any(abs(v - gamma**2) > eps for v in squares):
        raise ValueError("no common uniform optical spacing")
    h = delta / mp.sqrt(gamma)
    geom = []
    for a, b, c in zip(*(curves[key] for key in NAMES), strict=True):
        if a <= b or a <= c:
            raise ValueError("unresolved or reversed angular or clock contrast")
        s = h * mp.sqrt(2 * gamma / (a - b))
        lapse = mp.sqrt(a - c) / (mu * delta)
        geom.append(
            {
                "potential": (2 - a) / gamma,
                "optical": s,
                "lapse": lapse,
                "radius": s * lapse,
            }
        )
    return h, gamma, geom, curves


def patch_fit(h, geom):
    """Fit from just the first two optical sizes. Check normalization and all clocks."""
    ratio = geom[1]["optical"] / (2 * geom[0]["optical"])
    if ratio <= 1:
        raise ValueError("no positive inverse length from this ratio")
    d = mp.acosh(ratio)
    err = 0
    for j, row in enumerate(geom, 1):
        err = max(
            err,
            abs(row["optical"] / h - mp.sinh(j * d) / d),
            abs(row["lapse"] - 1 / mp.cosh(j * d)),
            abs(row["potential"] - 2),
        )
    return h / d, err


def measure(h, geom):
    """Right endpoint rule fixed before comparing calibrations."""
    distance = volume = 0
    report = []
    for row in geom:
        area = 4 * mp.pi * row["radius"] ** 2
        distance += h * row["lapse"]
        volume += area * h * row["lapse"]
        report.append((distance, area, volume))
    return report


def control(distort=False):
    # Center normalization N(0)=1. The instrument implements the supplied
    # point-sampled conformal potential, not a finite-difference curvature fit.
    n = 6
    delta = mp.mpf(1) / 4
    h = mp.mpf(1)
    mu = mp.mpf(3) / 2
    d = mp.log(mp.mpf(5) / 4)
    s = [h * mp.sinh(j * d) / d for j in range(1, n + 1)]
    lapse = [1 / mp.cosh(j * d) for j in range(1, n + 1)]
    if distort:
        lapse[2] *= mp.mpf(6) / 5
    g = (delta / h) ** 2
    diag = {
        k: [
            2 - g * (2 + l * (l + 1) * (h / x) ** 2) - (delta * f * v) ** 2
            for x, v in zip(s, lapse, strict=True)
        ]
        for k, l, f in [
            ("monopole", 0, 0),
            ("dipole", 1, 0),
            ("quadrupole", 2, 0),
            ("standard", 0, mu),
        ]
    }
    pilot = [0] * (n - 1) + [1]
    return (
        {k: send(row, g, pilot, 4 * n) for k, row in diag.items()},
        diag,
        g,
        delta,
        mu,
    )


def locate(curves, g, signals, tol):
    """Unit angular response (1,n_x,n_y,n_z). Unknown impulse and shell."""
    channels = [curves["monopole"]] + [curves["dipole"]] * 3
    n = len(channels[0])
    profiles = []
    for d, y in zip(channels, signals, strict=True):
        v = decode(d[::-1], [g * g] * (n - 1), y[:n])
        profiles.append([a / g**j for j, a in enumerate(v)][::-1])
    support = [i for i in range(n) if abs(profiles[0][i]) > tol]
    if len(support) != 1 or any(
        abs(v[j]) > tol for v in profiles for j in range(n) if j not in support
    ):
        raise ValueError("no single resolved shell")
    i = support[0]
    amp = profiles[0][i]
    direction = [v[i] / amp for v in profiles[1:]]
    if abs(sum(u * u for u in direction) - 1) > tol:
        raise ValueError("not a unit bearing")
    return i, amp, direction


def make():
    with mp.workdps(115):
        n = 6
        tol = mp.mpf("1e-68")
        receipt, truth, g, dt, mu = control()
        alt = control(True)[0]
        results = []
        for probe in (receipt, alt):
            h, gamma, geo, curves = infer(
                {k: probe[k][: 2 * n] for k in NAMES}, dt, mu, n, tol
            )
            assert abs(gamma - g) < tol
            length, error = patch_fit(h, geo)
            distance, area, volume = measure(h, geo)[-1]
            curves["quadrupole"] = [
                3 * v - 2 * u
                for u, v in zip(curves["monopole"], curves["dipole"], strict=True)
            ]
            for label, row in curves.items():
                pred = readout(row[::-1], [gamma**2] * (n - 1), 4 * n)
                assert (
                    max(abs(v - w) for v, w in zip(pred, probe[label], strict=True))
                    < tol
                )
            results.append(
                {
                    "clock_at_third_shell": float(geo[2]["lapse"]),
                    "distance": float(distance),
                    "outer_area": float(area),
                    "volume": float(volume),
                    "length_from_two_optical_shells": float(length),
                    "all_patch_checks": bool(error < tol),
                    "max_residual_over_0.1": bool(error > mp.mpf("0.1")),
                }
            )
            if probe is receipt:
                calibrated = curves, gamma
        curves, gamma = calibrated
        assert results[0]["all_patch_checks"] and results[1]["max_residual_over_0.1"]
        assert all(receipt[k] == alt[k] for k in ["monopole", "dipole", "quadrupole"])
        first = next(
            i
            for i, (a, b) in enumerate(
                zip(receipt["standard"], alt["standard"], strict=True)
            )
            if abs(a - b) > tol
        )
        assert first == 2 * (n - 3) + 1
        # Predict every quadrupole trace from withheld angular channels.
        x = [mp.mpf(c) / 7 for c in (2, -3, 6)]
        amp = -mp.mpf(5) / 3
        shell = 2
        launch = [amp if j == shell else 0 for j in range(n)]
        signals = [
            send(truth[label], g, [c * v for v in launch], n)
            for label, c in zip(["monopole"] + ["dipole"] * 3, [1] + x, strict=True)
        ]
        recovered, amount, bearing = locate(curves, gamma, signals, tol)
        assert recovered == shell and abs(amount - amp) < tol
        q = [amount if j == recovered else 0 for j in range(n)]
        angular_checks = 0
        for i in range(3):
            for j in range(i, 3):
                shift = mp.mpf(i == j) / 3
                expected = send(
                    truth["quadrupole"],
                    g,
                    [(x[i] * x[j] - shift) * u for u in launch],
                    4 * n,
                )
                inferred = send(
                    curves["quadrupole"],
                    gamma,
                    [(bearing[i] * bearing[j] - shift) * u for u in q],
                    4 * n,
                )
                assert (
                    max(abs(u - v) for u, v in zip(expected, inferred, strict=True))
                    < tol
                )
                angular_checks += len(expected)
        return {
            "scope": "2b. Supplied spherical conformal instruments only. No Level 202 field, angular symmetry, proper clock or radial profile is inferred by this control.",
            "units": "c=1, central interval 1/4, local frequency 3/2, step inferred as one. Endpoint sums for radial distance and volume.",
            "layers": n,
            "used_per_channel": 2 * n,
            "later_per_channel": 2 * n,
            "quadrupole_pilot_forecasts": 4 * n,
            "controls": results,
            "massless_equal_at_every_angle_in_model": True,
            "first_standard_difference_zero_based": first,
            "position": {
                "shell_from_centre": recovered + 1,
                "bearing": list(map(float, bearing)),
                "amplitude": float(amount),
                "quadrupole_entries_checked": angular_checks,
            },
            "absolute_comparison_tolerance": str(tol),
        }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
