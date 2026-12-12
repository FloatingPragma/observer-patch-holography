from fractions import Fraction as F
import json
import numpy as np

from . import measure as x


def z(signs):
    return complex(*(2 * p - 1 for p in signs))


def test_work_from_actual_signs():
    data = json.loads((x.HERE / "result.json").read_bytes())
    s, p = data["single"], data["paired"]
    a = z(p["positive_signs"])
    b = z(s["driven"]) * z(s["idle"]).conjugate()
    assert abs(a - b) < 4e-10 and abs(abs(a) - 0.9911406613) < 1e-9
    assert z(s["marked"]) == 0 and z(p["guarded_same"]) == 1
    assert abs(6 * np.angle(a) - float(F(data["gap"]))) < 1e-9
    assert abs(6 * np.angle(z(p["unguarded_same"]) / a) + 1) < 2e-9
    assert (
        abs(6 * np.angle(z(data["missed_pulse"]["driven"]) / z(s["driven"])) + 1 / 3)
        < 2e-9
    )
    assert data["tolerance"]["single"] < 0.000483


def test_independent_currents():
    t, m, D, f, _ = x.base.chart()
    q = np.zeros(80)
    q[[17, 32]] = -3
    q[list(x.src.TIPS)] = 1
    # Free gauge fixed by minimum norm. Never use the stored grounded inverse.
    E = np.linalg.lstsq(D, q, rcond=None)[0]
    k = t.seams.index((17, 19))
    c = t.seams.index((14, 17))
    assert np.linalg.norm(f.c[k]) == 0 and abs(E[k]) < 1e-10
    assert abs(0.5 - E[c] / 3 - 0.0254389572214204) < 1e-11
    data = json.loads((x.base.HERE / "result.json").read_bytes())
    for case in data["cases"][:4]:
        for b in case["blocks"]:
            for r in b["rows"]:
                U, P = [ch == "U" for ch in r["word"]]
                stock = q.copy()
                starts = E.copy()
                for i, j, fire in [(32, 70, U), (17, 19, P), (29, 70, b["traded"])]:
                    if fire:
                        d = 3 if i != 29 else stock[j] - stock[i]
                        starts[t.seams.index((i, j))] += d
                        stock[i] += d
                        stock[j] -= d
                current = np.zeros_like(E)
                for i, j in case["moves"]:
                    assert j != 19 and i != 19 and stock[j] == 0
                    current[t.seams.index(tuple(sorted((i, j))))] += (
                        stock[j] - stock[i]
                    ) * (1 if i < j else -1)
                    stock[i], stock[j] = stock[j], stock[i]
                assert current[c] == (0 if P else -3)
                assert abs(current @ (current + 2 * starts) / 18 - r["work"]) < 1e-9


def test_receipt():
    x.check(x.run(), json.loads((x.HERE / "result.json").read_bytes()), {}, floats=1e-9)
