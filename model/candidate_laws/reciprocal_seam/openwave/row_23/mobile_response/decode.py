"""Recover the applied frequency and transfer from pulse clocks and probe work."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from fractions import Fraction as F
from .mixed import prices, contrast, COLOUR, arms
from .bound import GRID, WINDOWS, predict, vectors

HERE = Path(__file__).resolve().parent
OUT = HERE / "records.json"


def forecast(bias, t, step, frequency):
    # Independent infinite-ladder potential formula, here restricted to ±40.
    # No circuit work, pulse propagator, measured gain, or cut eigenvectors.
    n = np.arange(-40, 41)
    w, r = divmod(n, 10)
    v = 5 * w**2 + w * r + r / 2 - bias * n / 3
    hop = np.diag(np.full(80, -0.5), 1)
    energy, states = np.linalg.eigh(hop + hop.T + np.diag(v))
    u = np.arange(step / 2, t, step)
    weights = (states.T @ (n * states[:, 0])) ** 2
    kernel = np.sin(np.outer(u, energy - energy[0])) @ weights
    return -(step / 5) * (np.exp(-1j * frequency * u) @ kernel)


def clock(row, widths, scale):
    step = 2 * np.arcsin(np.sqrt(row["spacing_hits"] / scale))
    assert abs(step - row["spacing"]) < 1e-12
    signed = np.array(row["signed_width_hits"], dtype=float)
    assert signed.shape == (8, round(row["duration"] / step))
    hand = np.sign(signed) * 2 * np.arcsin(np.sqrt(abs(signed) / scale))
    assert np.array_equal(hand[::2], -hand[1::2])
    inferred = []
    for e, a, b in zip(widths, hand[0::4], hand[2::4], strict=True):
        wave = (a + 1j * b) / (step * e)
        assert max(abs(abs(wave) - 1)) < 2e-6
        freq = np.angle(np.vdot(wave[:-1], wave[1:])) / step
        inferred.append(freq)
        u = row["duration"] - step * (np.arange(len(wave)) + 0.5)
        assert max(abs(wave - np.exp(-1j * row["command"] * u))) < 2e-6
    assert max(abs(f - row["command"]) for f in inferred) < 1e-7
    return max(abs(f - row["command"]) for f in inferred)


def decode(data):
    assert (
        data["design_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    prices(data["shift_energy_and_odd_work_x18"])
    table = np.array(data["shift_energy_and_odd_work_x18"])
    assert table[:, 0].tolist() == list(range(-48, 49))
    n = table[:, 0]
    w, r = divmod(n, 10)
    u = 5 * w**2 + w * r + r / 2
    for k, j in enumerate(range(-2, 4)):
        assert np.array_equal(table[:, 2 * k + 1], 18 * u - 6 * j * n + 10 * j * j)
        assert np.array_equal(table[:, 2 * k + 2], 20 * j - 6 * n)
    direct = (table[:, 4] - table[:, 2]) / 18
    assert np.ptp(direct) == 0
    direct = direct[0]
    widths, unit = data["widths"], data["work_divisions"]
    assert widths == [0.001, 0.0005] and unit == 10**11
    expected = {
        (j, t, float(s), float(w)) for j in (0, 1) for t, s in WINDOWS for w in GRID
    }
    reports = [predict(j, vectors(j)) for j in (0, 1)]
    for j, name in enumerate(("ground_beat", "biased_beat")):
        lo, hi = data[name]
        g, h = reports[j]["gap"]
        assert lo < g < h < hi
        assert [float(f) for f in GRID if lo < f < hi] == [reports[j]["winner"]]
    errors = [0.0, 0.0]
    extrapolation, worst_clock = 0.0, 0.0
    rows = []
    for row in data["measurements"]:
        j, t, s, f = (row[k] for k in ("bias", "duration", "spacing", "command"))
        assert (j, t, s, f) in expected
        expected.remove((j, t, s, f))
        worst_clock = max(worst_clock, clock(row, widths, data["clock_divisions"]))
        assert max(abs(w - row["absent"]) for w in row["parked"]) <= 3
        assert len(row["odd"]) == 8
        z, combined = [], []
        for index, width in enumerate(widths):
            a, b, c, d = row["odd"][4 * index : 4 * index + 4]
            z.append(complex(a - b, c - d) / (2 * width * direct * unit))
            e = F(str(width))
            # Unit terminal height on the real drive, zero on the imaginary.
            real = contrast(F(a, unit), F(b, unit), COLOUR, e)
            p, q = arms(F(c, unit), F(d, unit), COLOUR, F(0))
            combined.append(complex(real, (p - q) / (2 * e * COLOUR)))
            assert abs(combined[-1] - (1 + z[-1])) < 1e-12
        reference = forecast(j, t, s, f)
        for i, x in enumerate(z):
            errors[i] = max(errors[i], abs(x - reference))
        extrapolation = max(extrapolation, abs((4 * z[1] - z[0]) / 3 - reference))
        lower, upper = next(
            line[2:]
            for line in reports[j]["window_spacing_winner_min_rest_max"]
            if line[:2] == [t, s]
        )
        if f == reports[j]["winner"]:
            assert min(abs(v) for v in z) > lower
        else:
            assert max(abs(v) for v in z) < upper
        rows.append(
            [j, t, s, f]
            + [
                round(float(x), 6)
                for x in (
                    z[1].real,
                    z[1].imag,
                    abs(z[1]),
                    abs(reference),
                    abs(combined[1]),
                )
            ]
        )
    assert not expected
    assert errors[0] < 0.0031 and errors[1] < 0.0008 and extrapolation < 2e-6
    return {
        "bounds": reports,
        "clock_error_below": 1e-7 if worst_clock < 1e-7 else None,
        "worst_complex_error": [round(float(x), 7) for x in errors],
        "extrapolated_error_below": 2e-6,
        "direct_odd_work_per_turn": "10/9",
        "columns": [
            "bias",
            "actions",
            "spacing",
            "omega",
            "real",
            "imaginary",
            "induced_magnitude",
            "forecast_magnitude",
            "with_direct_magnitude",
        ],
        "comparisons": rows,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(json.dumps(decode(json.loads(OUT.read_bytes())), indent=2))
