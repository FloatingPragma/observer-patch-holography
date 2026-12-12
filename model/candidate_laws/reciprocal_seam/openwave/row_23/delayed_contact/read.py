"""Decode the signed transfer using only calibrated probabilities and seam records."""

import cmath
from hashlib import sha256
import json
from math import acos, cos, exp, sin
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAIR = HERE.parent / "pair_response"


def tone(values, rate, n):
    avg = sum(values[:n]) / n
    return (
        abs(sum((v - avg) * cmath.exp(1j * rate * j) for j, v in enumerate(values[:n])))
        / n
    )


def calibrate(i, records, optics):
    s = records["pairs"][i]
    first = complex(
        *(2 * u / records["divisions"] - 1 for u in records["first_tick_isolated"][i])
    )
    angle = cmath.phase(first)
    lines = []
    for line in optics["modes"]:
        x, y, z = line["amplitudes"]
        phi = acos((x + z) / (2 * y))
        weight = (line["incident_counts"][s["seam"]] / optics["divisions"]) ** 2
        lines.append((phi, weight, angle * weight / sin(phi)))
    gap = angle * (1 - sum(w for _, w, _ in lines))
    assert 0 < gap < min(t[0] for t in lines) / 5
    coherence = [
        cmath.exp(
            -1j * gap * n
            + sum(g * (cmath.exp(-1j * phi * n) - 1) for phi, _, g in lines)
        )
        for n in range(258)
    ]
    assert abs(coherence[1] - first.conjugate()) < 1e-9
    return gap, 2 * angle / s["displacement"], lines, coherence


def forecast(v, width, t):
    u, w = v[width], v[width + t]
    overlap = u**2 * abs(v[t]) ** 2 / w
    return (2 * u + w - 3 * overlap).imag / 32


def remove_late(settings, late, d):
    a, b, c, e = settings
    assert abs(a + b - c - e) <= 2
    return ((a + b) + (a - b) * cos(late) - (c - e) * sin(late)) / (2 * d)


def verify(data, records, optics):
    d = data["divisions"]
    assert d == 10**12 and data["manifest_sha256"] == records["manifest_sha256"]
    assert data["signs"] == [-1, 1] and data["final_turns"] == [
        "0",
        "pi",
        "pi/2",
        "-pi/2",
    ]
    assert data["witness_delays"] == [0, 17, 53, 160]
    assert len(data["pairs"]) == 3
    errors = {k: 0 for k in ("prediction", "raw", "comparison", "witness", "bound")}
    min_sine = 1
    for i, item in enumerate(data["pairs"]):
        p = records["pairs"][i]
        assert p["owners"] == item["owners"] and p["seam"] == item["seam"]
        gap, gain, lines, v = calibrate(i, records, optics)
        G = sum(g for _, _, g in lines)
        results = {}
        assert [x["mode"] for x in item["drives"]] == [0, 1]
        for wave in item["drives"]:
            track = wave["track"]
            assert len(track) == 257
            assert [r["width"] for r in wave["runs"]] == [1, 2]
            for run in wave["runs"]:
                L = run["width"]
                signs = run["signs"]
                small = sin(gain * sum(track[:L]) / d)
                min_sine = min(min_sine, abs(small))
                assert abs(small) > 1e-4
                amp = sum(g * abs(1 - cmath.exp(-1j * phi * L)) for phi, _, g in lines)
                bound = (
                    exp(-G)
                    * ((exp(G) - 1) + 3 * abs(v[L]) ** 2 * (exp(G + amp) - 1))
                    / 32
                )
                amplitude = exp(-G) * abs(1 + 3 * v[L] ** 2) / 64
                assert bound < 0.0085 and amplitude - bound > 0.048
                response = []
                for trial in signs:
                    assert len(trial["final"]) == 256
                    assert abs(trial["marked"] - d / 4 + trial["no_last"] / 2) <= 1
                    if wave["mode"] == 0:
                        raw = trial["next_seam"]
                        for k, n in enumerate(data["witness_delays"]):
                            for r, post in enumerate(trial["final"][n], 1):
                                shift = item["pulse"] * (post - trial["no_last"]) / d**2
                                errors["witness"] = max(
                                    errors["witness"],
                                    abs(shift - (raw[r][k] - raw[0][k]) / d),
                                )
                for n in range(256):
                    late = gain * sum(track[L : L + n]) / d
                    minus, plus = [
                        remove_late(trial["final"][n], sign * late, d)
                        for sign, trial in zip((-1, 1), signs, strict=True)
                    ]
                    K = (plus - minus) / (2 * small)
                    response.append(K)
                    predicted = forecast(v, L, n)
                    errors["prediction"] = max(errors["prediction"], abs(K - predicted))
                    uncorrected = (
                        signs[1]["final"][n][0] - signs[0]["final"][n][0]
                    ) / (2 * d * small)
                    errors["raw"] = max(errors["raw"], abs(K - uncorrected))
                    carrier = (
                        2 * v[L]
                        + exp(-G)
                        * (
                            cmath.exp(-1j * gap * (n + L))
                            - 3 * v[L] ** 2 * cmath.exp(1j * gap * (n + L))
                        )
                    ).imag / 32
                    assert abs(predicted - carrier) <= bound + 1e-12
                errors["bound"] = max(errors["bound"], bound)
                if wave["mode"] == 1:
                    errors["comparison"] = max(
                        errors["comparison"],
                        max(
                            abs(a - b)
                            for a, b in zip(response, results[L], strict=True)
                        ),
                    )
                else:
                    results[L] = response
                    for length in (128, 256):
                        values = [tone(response, gap * j, length) for j in (0.5, 1, 2)]
                        print(
                            i,
                            L,
                            length,
                            round(gap, 9),
                            *(round(r, 8) for r in values),
                            "bound",
                            round(bound, 8),
                        )
                        assert values[1] > max(values[0], values[2])
                    print(
                        "examples",
                        response[0],
                        response[17],
                        response[53],
                        min(response),
                        max(response),
                    )
    print("min |sin|", min_sine, "errors", errors)
    assert min_sine > 0.0025
    assert errors["prediction"] < 3e-10 and errors["comparison"] < 3e-10
    assert errors["witness"] < 2e-12 and errors["raw"] > 1e-4


def read():
    data = json.loads((HERE / "records.json").read_text())
    assert (
        data["design_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    assert set(data["inputs"]) == {"readings.json", "modes.json"}
    for name, h in data["inputs"].items():
        assert h == sha256((PAIR / name).read_bytes()).hexdigest()
    records, optics = [
        json.loads((PAIR / name).read_text())
        for name in ("readings.json", "modes.json")
    ]
    return data, records, optics


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(*read())
