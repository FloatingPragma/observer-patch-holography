"""Detector-only forecast from one-source pulses and three preparations of the A=0 arm."""

import cmath
from copy import deepcopy
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(phase, spatial):
    div = phase["divisions"]
    sites = phase["pairs"]

    def z(pair):
        return complex(*(2 * v / div - 1 for v in pair))

    kick = [p["displacement"] for p in sites]
    unit = [
        2 * cmath.phase(z(p)) / q**2
        for p, q in zip(phase["first_tick_isolated"], kick, strict=True)
    ]
    assert max(unit) - min(unit) < 1e-11
    eta = sum(unit) / 3
    pulses = phase["one_source_field_by_tick_receiver_source"]

    def turn(a, b, n):
        return eta * kick[b] * sum(row[b][a] for row in pulses[:n]) / div

    # The second forecast uses isolated records only. The matched wave
    # samples determine the displacement weights, including cross signs.
    lines = []
    for item in spatial["modes"]:
        x, y, w = item["amplitudes"]
        f = math.acos((x + w) / (2 * y))
        spike = [
            q * item["incident_counts"][p["seam"]] / spatial["divisions"]
            for p, q in zip(sites, kick, strict=True)
        ]
        lines.append((f, spike))

    def damping(a, b, n):
        return sum(
            eta * v[a] * v[b] * (1 - math.cos(n * f)) / (2 * math.sin(f))
            for f, v in lines
        )

    def single(a, n):
        return cmath.exp(-damping(a, a, n) + 0.5j * turn(a, a, n))

    gains = {}
    errors = {
        key: []
        for key in (
            "three_settings",
            "bare",
            "copy",
            "two_echoes",
            "impulses_alone",
            "population",
        )
    }
    simple = []
    norms = []
    phases = []
    for record in phase["trials"]:
        A, M, B = record["AMB"]
        t, s = record["t"], record["s"]
        T = t + s
        cold, hot = record["A0"], record["A1"]
        ze, zh = z(cold["echo"]), z(hot["echo"])
        u, v = z(cold["plus"]), z(cold["minus"])
        c = (u + v) / 2
        Y = turn(A, B, T)
        X = turn(A, M, t)
        W = turn(M, B, s)
        forecast = cmath.exp(1j * Y) * (
            c + (ze - c) * math.cos(X) + (u - v) / 2 * math.sin(X)
        )
        errors["three_settings"].append(abs(forecast - zh))
        for tag, key in (
            ("bare", "parked"),
            ("copy", "marked"),
            ("two_echoes", "echo_twice"),
        ):
            errors[tag].append(abs(cmath.exp(1j * Y) * z(cold[key]) - z(hot[key])))
        p0, p1 = [d["M_echo_blank_kept_moved"][2] / div for d in (cold, hot)]
        # A classical independent outgoing pulse with exactly those two frequencies.
        launch = cmath.exp(1j * W) - 1
        mimic = ze * cmath.exp(1j * Y) * (1 + p1 * launch) / (1 + p0 * launch)
        simple.append(abs(zh - mimic))
        H = turn(M, B, T) - W
        R = damping(M, B, T) + damping(M, B, t) - damping(M, B, s)
        U = turn(M, B, t)
        for bit, d in enumerate((cold, hot)):
            middle = single(M, t) * cmath.exp(1j * (bit * X + U / 2))
            probability = (1 - math.cos(U / 2) * middle.real) / 4
            errors["population"].append(abs(probability - (p0, p1)[bit]))
            overlap = math.cosh(R) * middle.real - 1j * math.sinh(R) * middle.imag
            predicted = (
                single(B, T)
                * cmath.exp(1j * (bit * Y + H / 2))
                * (math.cos(H / 2) + launch * (math.cos(H / 2) - overlap) / 4)
            )
            errors["impulses_alone"].append(abs(predicted - z(d["echo"])))
        rel = cmath.phase(zh / ze)
        phases.extend([abs(Y), abs(rel)])
        norms.extend([abs(ze), abs(zh)])
        assert min(abs(ze), abs(zh)) > 0.8 and max(abs(Y), abs(rel)) < 1.0
        assert abs(Y) > 1e-5
        gains[A, M, B, t, s] = (Y, rel, rel / Y, p1 - p0, abs(mimic - zh))
    assert min(norms) > 0.8
    assert max(errors["three_settings"]) < 1e-9
    for key in ("bare", "copy", "two_echoes"):
        assert max(errors[key]) < 1e-9
    assert max(errors["impulses_alone"]) < 1e-7
    assert max(errors["population"]) < 1e-7
    assert len(gains) == 132
    at12 = [gains[0, 1, 2, t, s][2] for t, s in ((1, 11), (6, 6))]
    assert abs(at12[0] - at12[1]) > 1e-3
    print("minimum contrast, maximum turn", min(norms), max(phases))
    print("maximum forecast errors", {k: max(v) for k, v in errors.items()})
    print(
        "probes with an independent-relay discrepancy above 1e-8",
        sum(x > 1e-8 for x in simple),
    )
    print("equal durations", at12)
    for k in (1, 2, 3, 6, 8, 11):
        print("first assignment, t =", k, gains[0, 1, 2, k, 11])

    # Re-read every mode by projecting the signed records using only
    # the measured incident templates. Also test a false bare response.
    bound = []
    for row in spatial["results"]:
        A, M, B = row["AMB"]
        actual = row["observations"]["echo"]
        dp = gains[A, M, B, 11, 11][3]
        for mode in spatial["modes"]:
            proj = mode["incident_counts"]

            def signal(values):
                return (
                    sum(p * v for p, v in zip(proj, values, strict=True))
                    / spatial["divisions"] ** 2
                )

            first = signal([v[A] for v in spatial["one_source_total_age"]])
            second = signal([v[M] for v in spatial["one_source_echo_age"]])
            if min(abs(first), abs(second)) <= 0.001:
                continue
            difference = signal([v - u for u, v in zip(*actual, strict=True)])
            inferred = (difference - first) / second
            assert abs(inferred - dp) < 4e-6
            assert abs(inferred) > 1e-3
            bound.append(abs(inferred - dp))
    assert len(bound) == 154
    print("signed mode checks", len(bound), max(bound))


def controls(phase, spatial):
    # A placed phase offset is resolved independently of the analyser gain.
    for gain in (0.2, 0.6, 0.95):
        z = gain * cmath.exp(0.8j)
        assert abs(cmath.phase(z * cmath.exp(0.07j) / z) - 0.07) < 1e-13
    changed = deepcopy(phase)
    changed["one_source_field_by_tick_receiver_source"][2][2][0] += (
        phase["divisions"] // 8
    )
    try:
        read(changed, spatial)
    except AssertionError:
        return
    raise AssertionError("Failed to reject a corrupted impulse")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please enable assertions")
    panel = json.loads((HERE / "readings.json").read_text())
    lamps = json.loads((HERE / "modes.json").read_text())
    read(panel, lamps)
    controls(panel, lamps)
