"""Independent field samples, terminal counts and price controls."""

from fractions import Fraction as F
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.receiver import (
    measure as m,
)

DATA = json.loads(m.OUT.read_bytes())


def contrast(row):
    return complex(2 * row["X"] - 1, 2 * row["Y"] - 1)


def test_replay_and_controls():
    m.check_readings(m.run(), DATA, 2e-8)
    assert DATA["pulse_work"] == "11/180"
    for key in ("copied_address", "no_opening"):
        assert contrast(DATA["controls"][key]) == 0
    assert DATA["controls"]["moved_before_return"] == 0.5
    assert DATA["controls"]["moved_without_opening"] == 0
    # Sharp matter on all contacts after release is quiet.
    for a in range(1, 6):
        for b in range(1, 6):
            (t,) = m.repair_terms(a, b)
            assert (t.left, t.right, t.flux, t.collar) == (a, b, 0, None)
    row = DATA["cases"]["5-14"]
    assert row["first_phase"] == "-1/4756725"
    assert row["ages"]["3"]["idle"] == row["ages"]["3"]["pulse"]
    held = row["ages"]["1024"]
    assert held["idle"]["Y"] - held["pulse"]["Y"] > 0.00377


def test_original_idle():
    # In the original two-opening calculation take 5–21's stay branch.
    old = json.loads((m.OUT.parents[4] / "row_04/two_returns/result.json").read_bytes())
    assert old["contacts"] == DATA["contacts"]
    assert old["archive_sha256"] == DATA["archive_sha256"]
    checked = []
    for row in old["rows"]:
        key = "5-14" if row["sign"] == 1 else "5-32"
        if row["age"] in m.AGES:
            x, y = np.array(row["echo"])[:, 0, 1] / old["unit"]
            idle = DATA["cases"][key]["ages"][str(row["age"])]["idle"]
            assert abs(contrast(idle) - complex(x, y)) < 3e-10
            checked.append(row["age"])
    assert sorted(checked) == sorted([0, 1, 4, 150, 1024] * 2)


def test_forecast_from_held_fields():
    # Pulse and receiver responses propagated separately in the time domain.
    chart, C, area, D, *_ = m.acquire.chart(1)
    c, d = C.toarray(), D.toarray()
    i, j = [chart.seams.index(x) for x in (m.SOURCE, m.PAIR)]
    w = c / np.sqrt(area)
    k, v = np.linalg.eigh(w.T @ w)
    assert abs(k[0]) < 1e-12 < k[1]
    k, v = k[1:], v[:, 1:]
    nu = np.sqrt(k * (1 - k / 36))

    def step(e, b):
        b -= (c.T @ e) / (3 * area)
        e += c @ b / 3

    for a in (5, 21):
        for h in (14, 32):
            case = DATA["cases"][f"{a}-{h}"]
            q = np.zeros(80)
            q[m.COLOURS] = 1
            q[[a, h]] = -3
            base = np.linalg.lstsq(d, q, rcond=None)[0]
            np.testing.assert_allclose(d @ base, q, atol=1e-12)
            pulse, e = np.zeros(105), np.zeros(105)
            magnet, b = np.zeros(27), np.zeros(27)
            pulse[i] = 3 if a == 5 else -3
            step(pulse, magnet)
            pulse[i] -= 3 if a == 5 else -3
            np.testing.assert_allclose(d @ pulse, 0, atol=1e-12)
            np.testing.assert_allclose(base @ pulse, 0, atol=1e-12)
            e[j] = 3 if h == 14 else -3
            impulse = e.copy()
            idle_phase = shift = 0.0
            for n in range(max(m.AGES) + 1):
                if n < 4:
                    assert abs(float(F(case["first_fields"][n])) - pulse[j]) < 1e-14
                if n in m.AGES:
                    row = case["ages"][str(n)]
                    assert abs(row["shift"] - shift) < 1e-10
                    # Vacuum overlap from the residual after undoing the write.
                    y = (v.T @ w.T @ (e - impulse)) / k
                    p = v.T @ (np.sqrt(area) * b)
                    power = ((nu * y) ** 2 + (p - k * y / 6) ** 2) / (36 * nu)
                    for name, extra in (("idle", 0), ("pulse", shift)):
                        z = np.exp(-power.sum() / 2 + 1j * (idle_phase + extra))
                        assert abs(contrast(row[name]) - z) < 2e-9
                idle_phase -= impulse @ (e + 2 * base) / 108
                shift -= impulse @ pulse / 54
                step(e, b)
                step(pulse, magnet)


def test_material_difference():
    assert DATA["shift_bound"] < 0.03
    for name, delta in (("field", 0), ("both", 0), ("only_32", 1 / 12)):
        result = DATA["reversal"][name]
        assert abs(result["difference"] - delta) < 1e-8
        assert result["held_angles"] == [-6 * delta] * 4
    for key, case in DATA["cases"].items():
        sign = 1 if key.endswith("-14") else -1
        for n in (1, 9):
            row = case["ages"][str(n)]
            for name in ("pulse", "idle"):
                assert row["both"][name] == row[name]
                delta = (
                    -3
                    * np.angle(contrast(row["only_32"][name]) / contrast(row[name]))
                    / n
                )
                assert abs(delta - sign / 12) < 2e-9

            # A ratio using pulse and idle alone erases even the planted difference.
            def signal(z):
                return contrast(z["pulse"]) / contrast(z["idle"])

            assert abs(signal(row) - signal(row["only_32"])) < 1e-9
