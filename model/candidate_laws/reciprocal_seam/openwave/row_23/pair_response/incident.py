"""Incident modes at fixed local contact. Direct Weyl histories and a receiver-only test."""

import argparse
import cmath
from itertools import product
import json
import math

import numpy as np

if __package__:
    from . import measure, modes
else:
    import measure
    import modes

HERE = measure.HERE
N = 11


def drive(inst, signal, a):
    """Prepare a coherent electric displacement before the writes, carry both flags unread."""
    f = inst.f
    start = (
        f.mode_kick(signal)
        / f.w
        * (f.Om - 0.5j * f.h * f.w)
        / np.sqrt(2 * measure.KAPPA * f.Om)
    )
    rot = np.exp(-1j * N * f.phi)

    def interval(amp, v, words):
        shift = inst.alpha @ words
        grad = inst.coulomb @ words
        phase = np.vdot(v, shift).imag - N * f.h * (grad @ grad) / (2 * measure.KAPPA)
        v = rot * (v + shift)
        phase -= np.vdot(v, shift).imag
        return amp * cmath.exp(1j * phase), v - shift

    z, mark = 0j, 0j
    weights = np.zeros(3, dtype=complex)
    for j in range(3):
        arm = {}
        for b, m in product(range(2), repeat=2):
            c, v = interval(1, start, [a, m, b])
            arm[b, m] = interval(c, v, [a, int(j == 2), b])
        for n, m in product(range(2), repeat=2):
            coef = measure.J[j, n + 1] * measure.J[j, m + 1]
            term = coef * inst.inner(arm[1, n], arm[0, m]) / 2
            z += term
            if n == m:
                mark += term
            for b in range(2):
                weights[j] += coef * inst.inner(arm[b, n], arm[b, m]) / 4
    assert max(abs(weights.imag)) < 1e-11 and abs(sum(weights) - 1) < 1e-11
    return {
        "echo": measure.detector(z),
        "marked": measure.detector(mark),
        "blank_kept_moved": [measure.counter(p) for p in weights.real],
    }


def collect(inst, records, lights):
    vectors, cal = modes.templates(inst)
    assert cal == lights["modes"]
    assert np.max(abs(inst.f.Gm.T @ vectors)) < 1e-12
    quiet = next(
        r for r in records["trials"] if r["AMB"] == [0, 1, 2] and r["t"] == r["s"] == N
    )
    for a in (0, 1):
        undriven = drive(inst, vectors[:, 0] * 0, a)
        reference = quiet["A" + str(a)]
        for k in ("echo", "marked", "blank_kept_moved"):
            v = reference["M_echo_blank_kept_moved" if k == "blank_kept_moved" else k]
            assert max(abs(np.array(undriven[k]) - v)) <= 1
    waves = []
    for j, signal in enumerate(vectors.T):
        v = inst.f.classical(signal, 2 * N, watch=inst.seams[1:])[0]
        waves.append(
            {
                "mode": j,
                "M_and_B_seam_counts": np.rint(v * measure.QUANTA)
                .astype(np.int64)
                .tolist(),
                "A0": [drive(inst, sign * signal, 0) for sign in (-1, 1)],
                "A1": [drive(inst, sign * signal, 1) for sign in (-1, 1)],
            }
        )
    return {
        "design_sha256": measure.sha(HERE / "INCIDENT_DESIGN.md"),
        "readings_sha256": measure.sha(HERE / "readings.json"),
        "modes_sha256": measure.sha(HERE / "modes.json"),
        "holds": [N, N],
        "divisions": measure.QUANTA,
        "pulse_order": [-1, 1],
        "waves": waves,
    }


def verify(records, lights, data):
    """No modes, branch amplitudes or model constants enter this decoder."""
    d = records["divisions"]
    for key, filename in (
        ("design_sha256", "INCIDENT_DESIGN.md"),
        ("modes_sha256", "modes.json"),
        ("readings_sha256", "readings.json"),
    ):
        assert data[key] == measure.sha(HERE / filename)
    assert data["pulse_order"] == [-1, 1] and data["holds"] == [N, N]
    assert data["divisions"] == d and len(data["waves"]) == len(lights["modes"]) == 26

    def z(pair):
        return complex(*(2 * v / d - 1 for v in pair))

    quiet = next(
        r for r in records["trials"] if r["AMB"] == [0, 1, 2] and r["t"] == r["s"] == N
    )
    p = quiet["A0"]
    C = (z(p["plus"]) + z(p["minus"])) / 2
    Q = (z(p["plus"]) - z(p["minus"])) / 2
    P = z(p["echo"]) - C
    q = records["pairs"][1]["displacement"]
    gain = 2 * cmath.phase(z(records["first_tick_isolated"][1])) / q
    x, y = [
        gain
        * sum(
            row[i][0] for row in records["one_source_field_by_tick_receiver_source"][:n]
        )
        / d
        for i, n in ((1, N), (2, 2 * N))
    ]
    largest_z = largest_p = largest_window = 0
    resolved = 0
    for a in (0, 1):
        which = "A" + str(a)
        base = quiet[which]
        p0 = base["M_echo_blank_kept_moved"][2] / d
        slopes = []
        raw = []
        for j, row in enumerate(data["waves"]):
            assert row["mode"] == j
            track = row["M_and_B_seam_counts"]
            assert len(track) == 2 * N
            assert max(abs(v) for pair in track for v in pair) < 0.25 * d
            X = gain * sum(w[0] for w in track[:N]) / d
            Y = gain * sum(w[1] for w in track) / d
            first = track[0][0] / d
            u, v, w = lights["modes"][j]["amplitudes"]
            freq = math.acos((u + w) / (2 * v))
            window = math.sin(N * freq) / math.sin(freq)
            largest_window = max(largest_window, abs(X - gain * first * window))
            delta = math.sin(X)
            for sign, obs in zip((-1, 1), row[which], strict=True):
                moved = obs["blank_kept_moved"]
                assert min(moved) >= 0 and abs(sum(moved) - d) <= 2
                assert moved[1] == moved[2]
                phase = a * x + sign * X
                pred = cmath.exp(1j * (a * y + sign * Y)) * (
                    C + P * math.cos(phase) + Q * math.sin(phase)
                )
                marked = cmath.exp(1j * sign * Y) * z(base["marked"])
                largest_z = max(
                    largest_z,
                    abs(pred - z(obs["echo"])),
                    abs(marked - z(obs["marked"])),
                )
            if abs(delta) <= 1e-6:
                continue
            assert abs(delta) > 3.5e-5
            resolved += 1
            low, high = [obs["blank_kept_moved"][2] / d for obs in row[which]]
            slope = (high - low) / (2 * delta)
            slopes.append(slope)
            raw.append(slope * X / first)
            if j == 0:
                trained = slope
            else:
                mean = (1 - (1 - 4 * p0) * math.cos(X)) / 4
                largest_p = max(
                    largest_p,
                    abs(high - mean - trained * delta),
                    abs(low - mean + trained * delta),
                )
                if j == 25:
                    assert abs(high - mean - 1.5 * trained * delta) > 1e-5
            if j in (0, 10, 25):
                print(a, j, freq, first, X, low, high, raw[-1], slope)
        print(
            which,
            "slope range",
            min(slopes),
            max(slopes),
            "per first field",
            min(raw),
            max(raw),
        )
        assert max(slopes) - min(slopes) < 2e-6
        assert min(raw) < 0 < max(raw)
    print(
        "resolved, maximum errors B, M, window:",
        resolved,
        largest_z,
        largest_p,
        largest_window,
    )
    assert resolved == 52
    assert largest_z < 1e-9 and largest_p < 1e-9 and largest_window < 1e-9


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=measure.Path, default=measure.LDC)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--read-only", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Please enable assertions")
    readings = json.loads((HERE / "readings.json").read_text())
    modes_book = json.loads((HERE / "modes.json").read_text())
    dest = HERE / "incident.json"
    if args.read_only:
        book = json.loads(dest.read_text())
    else:
        field, pairs, source = measure.preparation(args.ldc.resolve(), None)
        book = collect(measure.Instrument(field, pairs), readings, modes_book)
    verify(readings, modes_book, book)
    if args.write:
        dest.write_text(json.dumps(book, indent=1) + "\n")
    elif book != json.loads(dest.read_text()):
        raise SystemExit("Incident-wave receipt mismatch")
