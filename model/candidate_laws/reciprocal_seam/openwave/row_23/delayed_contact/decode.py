"""Held charge-to-charge forecasts from the earlier isolated optics. No simulator imports."""

import cmath
from hashlib import sha256
import json
import math
from read import read, HERE, calibrate, forecast, tone
from bound import bound, gradient, principal


def turn(x):
    return cmath.exp(-1j * x)


def at_zero_late(bank, y):
    a, b, c, d = bank
    return ((a + b) + (a - b) * math.cos(y) - (c - d) * math.sin(y)) / 2


class Calibration:
    def __init__(self, records, optics):
        self.gap, self.gains, self.lines, self.v = zip(
            *(calibrate(i, records, optics) for i in range(3)), strict=True
        )
        self.phi = [p for p, w, g in self.lines[0]]
        theta = self.gains[0] * records["pairs"][0]["displacement"] / 2
        self.shapes = [
            [
                line["incident_counts"][p["seam"]] / optics["divisions"]
                for line in optics["modes"]
            ]
            for p in records["pairs"]
        ]
        self.cross = {}
        self.static = {}
        self.theta = {}
        for i in range(3):
            for j in range(3):
                w = [
                    theta * a * b
                    for a, b in zip(self.shapes[i], self.shapes[j], strict=True)
                ]
                self.static[i, j] = 2 * (theta * (i == j) - sum(w))
                g = [x / math.sin(f) for x, f in zip(w, self.phi, strict=True)]
                self.cross[i, j] = g
                self.theta[i, j] = [
                    self.static[i, j] * n
                    + 2
                    * sum(z * math.sin(n * f) for z, f in zip(g, self.phi, strict=True))
                    for n in range(280)
                ]

    def gram(self, m, b, L, t, s):
        # Only four distinct charge histories at M. The earlier radiation
        # changes both visibility and the phase registered by B.
        v = self.v[m]
        vac = [1, v[t], v[L], v[t + L]]
        dot = [[0j] * 4 for _ in range(4)]
        offset = [0j] * 4
        for f, g, h in zip(self.phi, self.cross[m, m], self.cross[m, b], strict=True):
            x = [
                0,
                turn(f * t) - 1,
                turn(f * t) * (turn(f * L) - 1),
                turn(f * (t + L)) - 1,
            ]
            for j in range(4):
                offset[j] += h * x[j].conjugate() * (1 - turn(-s * f))
                for k in range(4):
                    dot[j][k] += g * x[j].conjugate() * x[k]
        return [
            [
                vac[j].conjugate()
                * vac[k]
                * cmath.exp(dot[j][k] + offset[j] - offset[k].conjugate())
                for k in range(4)
            ]
            for j in range(4)
        ]


def predict_b(matrix, bare, step, delta, late):
    # Amplitudes of the blank, unshifted and shifted outcomes before
    # the last contact. The fourth vector below gives the new moved
    # amplitude after the contact.
    x, y = turn(delta), turn(late)

    def expect(u):
        return sum(
            a.conjugate() * matrix[j][k] * b
            for j, a in enumerate(u)
            for k, b in enumerate(u)
        )

    before = expect([0, y / 4, 0, -x * y / 4])
    total = (
        before
        + expect([1 / math.sqrt(8), 0, -x / math.sqrt(8), 0])
        + expect([0.75, 0, x / 4, 0])
    )
    return [bare * (total + step * before)] + [
        bare * (total + step * expect([-1 / 8, y * z / 8, -3 * x / 8, -x * y * z / 8]))
        for z in (1, -1, -1j, 1j)
    ]


def verify(book, records, optics, controls):
    d = book["divisions"]
    assert d == 10**12 and book["ages"] == list(range(256)) and book["B_records"] == 11
    assert book["M_settings"] == ["omit", "0", "pi", "pi/2", "-pi/2"] and book[
        "A_words"
    ] == [0, 1]
    assert book["readings"] == ["B_seam", "B_moved", "B_moved_quarter"]
    assert [(r["AMB"], r["width"]) for r in book["trials"]] == [
        ([0, 1, 2], 1),
        ([0, 1, 2], 2),
        ([0, 2, 1], 1),
        ([0, 2, 1], 2),
    ]
    cal = Calibration(records, optics)
    pulses = controls["single_source"]
    prior = records["one_source_field_by_tick_receiver_source"]
    assert d == controls["divisions"] and pulses[: len(prior)] == prior
    assert len(pulses) == 270
    standalone = [
        [complex(2 * u / d - 1, 1 - 2 * w / d) for u, w in row]
        for row in controls["isolated"]
    ]
    for i in range(3):
        assert max(abs(standalone[i][t] - cal.v[i][t]) for t in range(258)) < 1e-7
        assert min(abs(v) for v in standalone[i]) > 0.92
        assert max(abs(p[j][i]) / d for p in pulses for j in range(3) if j != i) < 1

    def dose(i, j, start, end):
        return cal.gains[j] * sum(row[j][i] for row in pulses[start:end]) / d

    errors = {k: 0 for k in ("raw_B", "seam", "correlation", "coupling", "missing")}
    for r in book["trials"]:
        A, m, b = r["AMB"]
        L = r["width"]
        s = book["B_records"]
        start = r["first"]
        assert start == next(
            j for j, row in enumerate(pulses) if abs(row[m][A] / d) > 1e-8
        )
        c = start + L
        X = cal.gains[m] * sum(row[m][A] for row in pulses[start:c]) / d
        assert abs(r["center"] / d + X / 2) < 1e-12
        norm = 2 * math.sin(X / 2)
        pulse = pulses[s][b][m] / d
        step = turn(cal.theta[m, b][s]) - 1
        step_read = turn(dose(m, b, 0, s)) - 1
        gap = cal.gap[m]
        sigma, error, lower = bound(cal, m, b, L, s)
        print("Other lines below", error, "principal line above", lower)
        assert abs(norm) > 0.0003 and abs(pulse) > 0.040 and abs(step) > 0.08
        field, charged, rawphase, rawelectric = [], [], [], []
        for t in book["ages"]:
            T = c + t
            matrix = cal.gram(m, b, L, t, s)
            values = []
            for a, bank in enumerate(r["banks"]):
                late = a * (cal.theta[A, m][T] - cal.theta[A, m][c])
                bare = cal.v[b][s] * turn(
                    a * (cal.theta[A, b][T + s] - cal.theta[A, b][T])
                )
                Y = a * dose(A, m, c, T)
                measured_bare = standalone[b][s] * turn(a * dose(A, b, T, T + s))
                assert abs(measured_bare) > 0.92 and abs(step_read) > 0.08
                assert len(bank) == 5 and all(len(j) == 256 for j in bank)
                edata, real, imag = zip(*(j[t] for j in bank), strict=True)
                actual = [
                    complex(1 - 8 * x / d, 1 - 8 * y / d)
                    for x, y in zip(real, imag, strict=True)
                ]
                pred = predict_b(matrix, bare, step, (a - 0.5) * X, late)
                assert max(map(abs, edata)) < d and min(abs(z) for z in actual) > 0.9
                assert abs(sum(actual[1:3]) - sum(actual[3:])) < 3e-11
                assert abs(sum(edata[1:3]) - sum(edata[3:])) <= 2
                errors["raw_B"] = max(
                    errors["raw_B"],
                    max(abs(x - y) / 8 for x, y in zip(pred, actual, strict=True)),
                )
                errors["missing"] = max(errors["missing"], abs(actual[0] - actual[1]))

                def contact(bank):
                    return (at_zero_late(bank[1:], late) - bank[0]) / (step * bare)

                values.append(
                    (
                        (at_zero_late(actual[1:], Y) - actual[0])
                        / (step_read * measured_bare),
                        contact(pred),
                        (at_zero_late(edata[1:], Y) - edata[0]) / (pulse * d),
                        cmath.phase(actual[1] / actual[0]),
                        (edata[1] - edata[0]) / d,
                    )
                )
            C, P, E, phase, signed = [
                a - b for a, b in zip(values[1], values[0], strict=True)
            ]
            K = forecast(standalone[m], L, t) + standalone[m][L].imag / 8
            derivative = gradient(matrix)
            assert abs(derivative - principal(cal, m, L, t, sigma)) < error + 1e-12
            assert abs(derivative - P / norm) < 2e-10
            field.append(E / norm)
            charged.append(C / norm)
            assert max(abs(charged[-1]), abs(field[-1])) < 0.25
            rawphase.append(phase)
            rawelectric.append(signed)
            errors["seam"] = max(errors["seam"], abs(K - field[-1]))
            errors["coupling"] = max(errors["coupling"], abs(C - P) / abs(norm))
            errors["correlation"] = max(errors["correlation"], abs(charged[-1] - K))
        print(
            m,
            L,
            "drive",
            X,
            "pulse",
            pulse,
            "shift",
            cal.static[A, m],
            "seam raw",
            max(map(abs, rawelectric)),
            "phase raw",
            max(map(abs, rawphase)),
        )
        for label, bank in (
            ("signed", field),
            ("charged", charged),
            ("raw phase", rawphase),
            ("raw seam", rawelectric),
        ):
            for n in (128, 256):
                vals = [tone(bank, gap * scale, n) for scale in (0.5, 1, 2)]
                print(label, n, *(f"{v:.9g}" for v in vals))
                assert vals[1] > max(vals[0], vals[2])
                if label in ("charged", "signed"):
                    assert vals[1] - max(vals[0], vals[2]) > 0.02
    print(errors)
    assert errors["raw_B"] < 1e-10
    assert errors["seam"] < 1e-6 and errors["coupling"] < 2e-6
    assert errors["missing"] > 0.02 and errors["correlation"] > 0.007
    return errors


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    data, records, optics = read()
    book = json.loads((HERE / "transfers.json").read_text())
    assert (
        book["design_sha256"]
        == sha256((HERE / "TRANSFER_DESIGN.md").read_bytes()).hexdigest()
    )
    assert (
        book["reference_sha256"]
        == sha256((HERE / "records.json").read_bytes()).hexdigest()
    )
    controls = json.loads((HERE / "controls.json").read_text())
    assert (
        controls["transfers_sha256"]
        == sha256((HERE / "transfers.json").read_bytes()).hexdigest()
    )
    verify(book, records, optics, controls)
