"""Forecast the fixed-time B comparison from independent signed impulse and phase records."""

from hashlib import sha256
import cmath
import json
from read import HERE, read, calibrate


def verify(book, controls, older, optics, fixed):
    d = book["divisions"]
    assert d == controls["divisions"] == 10**12
    assert book["incident_amplitude"] == 1e-4 and book["receiver_records"] == 11
    assert book["order"] == ["cos+", "cos-", "sin+", "sin-"] and book["settings"] == [
        "unmarked",
        "omitted",
        "marked",
    ]
    assert [(bank["AMB"], bank["N"]) for bank in book["banks"]] == [
        ([A, M, 0], n) for A, M in ((1, 2), (2, 1)) for n in (128, 256)
    ]
    s = controls["single_source"]
    largest = {
        k: 0
        for k in (
            "signed",
            "calibration",
            "null",
            "replay",
            "finite",
            "wave",
            "departure",
        )
    }
    fixed_error = 0
    fixed_correction = 0
    assert fixed["split"] == 2
    for bank, control in zip(book["banks"], fixed["banks"], strict=True):
        assert bank["AMB"] == control["AMB"] and bank["N"] == control["N"]
        A, M, B = bank["AMB"]
        n = bank["N"]
        T = n + 2
        gap, gain, _, _ = calibrate(M, older, optics)
        v = [complex(2 * x / d - 1, 1 - 2 * y / d) for x, y in controls["isolated"][M]]
        e = [row[M][A] / d for row in s]
        assert max(abs(e[0]), abs(e[1])) < 1e-11 and abs(e[2]) > 0.001
        h = [e[j + 2] - e[j + 1] for j in range(n)]
        f = s[11][B][M] / d
        assert abs(f) > 0.005
        laws = bank["launch_index_means"]
        assert len(laws) == n + 1
        bare = [p / d for p in laws[-1]]
        # One launched pulse at j, split at k. The accumulated exposure
        # telescopes between those two independently measured impulse samples.
        expected = []
        for j in range(n):
            delta = [
                gain * (e[T - j - 1] - (e[k - j - 1] if k > j else 0))
                for k in range(2, T)
            ]
            pulse = -sum(
                (v[T - k] * (cmath.exp(-1j * x) - 1)).real
                for k, x in enumerate(delta, 2)
            ) / (8 * n)
            expected.append(pulse)
            prediction = f * pulse
            actual = (laws[j][0] - laws[j][1]) / d - bare[0] + bare[1]
            largest["signed"] = max(largest["signed"], abs(actual - prediction))
        fixed_summary = []
        triplet = []
        for shot, check, scale in zip(
            bank["shots"], control["shots"], (0.5, 1, 2), strict=True
        ):
            assert check["scale"] == scale
            assert shot["scale"] == scale
            wave = [1e-4 * cmath.exp(1j * gap * scale * (n - 1 - j)) for j in range(n)]
            w = []
            for j, x in enumerate(wave):
                w.append((x - sum(w[k] * h[j - k] for k in range(j))) / h[0])
            assert sum(map(abs, w)) < 0.237
            for j, x in enumerate(wave):
                largest["wave"] = max(
                    largest["wave"], abs(sum(w[k] * h[j - k] for k in range(j + 1)) - x)
                )
            for i, r in enumerate(shot["mixtures"]):
                inp = [((p.imag if i >= 2 else p.real) * (-1) ** i) for p in w]
                prob = [max(a, 0) for a in inp]
                assert min(prob) >= 0 and sum(prob) <= 1
                largest["calibration"] = max(
                    largest["calibration"], abs(sum(prob) - r["pulse_probability"] / d)
                )
                for t in range(3):
                    value = bare[t] + sum(
                        (z[t] / d - bare[t]) * p
                        for z, p in zip(laws[:-1], prob, strict=True)
                    )
                    largest["replay"] = max(
                        largest["replay"], abs(value - r["means"][t] / d)
                    )

            def measured(setting):
                return sum(
                    q * (u["means"][setting] - u["means"][1]) / d
                    for q, u in zip((1, -1, 1j, -1j), shot["mixtures"], strict=True)
                )

            S = [gain * sum(wave[k:]) for k in range(n)]
            factor = sum(S) / n
            assert abs(f * factor) > 4e-7
            measured_gain = measured(0) / (f * factor)
            forecast = sum(p * q for p, q in zip(w, expected, strict=True)) / factor
            linear = -sum(v[n - k].imag * val for k, val in enumerate(S)) / (
                8 * n * factor
            )
            largest["departure"] = max(
                largest["departure"], abs(measured_gain - forecast)
            )
            largest["null"] = max(largest["null"], abs(measured(2) / (f * factor)))
            largest["finite"] = max(largest["finite"], abs(forecast - linear))
            print(
                A,
                M,
                n,
                scale,
                "gain",
                round(abs(measured_gain), 7),
                "expected",
                round(abs(forecast), 7),
                "weak",
                round(abs(linear), 7),
                "signed",
                abs(measured(0)),
                "sum",
                sum(map(abs, w)),
            )
            triplet.append(abs(measured_gain))
            # Keep the particular first split. Its drive integral is S[0].
            calc = (
                sum(
                    -q * (v[n] * (cmath.exp(-1j * gain * e[T - j - 1]) - 1)).real / 8
                    for j, q in enumerate(w)
                )
                / S[0]
            )
            first_raw = sum(
                q * (u[0] - u[1]) / d
                for q, u in zip((1, -1, 1j, -1j), check["means"], strict=True)
            )
            assert abs(f * S[0]) > 2.3e-7
            fixed_gain = first_raw / (f * S[0])
            fixed_error = max(fixed_error, abs(fixed_gain - calc))
            fixed_correction = max(fixed_correction, abs(calc + v[n].imag / 8))
            fixed_summary.append(
                (round(abs(fixed_gain), 8), round(abs(calc), 8), abs(f * S[0]))
            )
        print("fixed initial slope", -v[n].imag / 8, fixed_summary)
        fixed_peaks = [x for x, _, _ in fixed_summary]
        assert fixed_peaks[1] - max(fixed_peaks[0], fixed_peaks[2]) < 0.0001
        gap_from_detuned = triplet[1] - max(triplet[0], triplet[2])
        print("line gap", gap_from_detuned)
        assert gap_from_detuned > 0.0406
    print(largest)
    print("fixed error and correction", fixed_error, fixed_correction)
    assert fixed_error < 1.11e-6 and 0.013 < fixed_correction < 0.014
    assert largest["signed"] < 2e-12
    assert largest["calibration"] < 1e-12 and largest["wave"] < 1e-15
    assert largest["null"] < 4e-6 and largest["replay"] < 1e-12
    assert largest["finite"] < 0.000289 and largest["departure"] < 1.2e-6


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    data, older, optics = read()
    controls = json.loads((HERE / "controls.json").read_text())
    book = json.loads((HERE / "drive.json").read_text())
    assert (
        book["controls_sha256"]
        == sha256((HERE / "controls.json").read_bytes()).hexdigest()
    )
    assert (
        book["design_sha256"]
        == sha256((HERE / "DRIVE_DESIGN.md").read_bytes()).hexdigest()
    )
    fixed = json.loads((HERE / "fixed.json").read_text())
    assert (
        fixed["drive_sha256"] == sha256((HERE / "drive.json").read_bytes()).hexdigest()
    )
    assert (
        fixed["design_sha256"]
        == sha256((HERE / "FIXED_DESIGN.md").read_bytes()).hexdigest()
    )
    verify(book, controls, older, optics, fixed)
