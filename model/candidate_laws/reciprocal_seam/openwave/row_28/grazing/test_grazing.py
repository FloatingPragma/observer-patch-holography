from fractions import Fraction as F
import json
from math import acos, acosh, asin, atan2, atanh, cos, isclose, pi, sin, sqrt, tan

from scipy.integrate import quad
from model.candidate_laws.reciprocal_seam.openwave.row_28.grazing import measure as m


def test_survey():
    obs = json.loads((m.HERE / "record.json").read_text())
    assert json.loads(json.dumps(m.compare())) == obs
    assert obs["tally"] == dict(
        triples=34220, mutual=2652, right_corners=503, two_acute=86, flat=16, deficit=15
    )
    hits = obs["survivors"]
    assert {x["lapse"] for x in hits if (x["centre"], x["outer"]) == (1, 37)} == {
        "588/2537",
        "243/344",
    }
    assert max(F(x["lapse"]) for x in hits) == F(6, 7)
    for panel in obs["clocks"].values():
        lo, hi = panel["ppm"]
        assert 997000 < lo <= 1000000 <= hi < 1003000
        assert set(panel["ports"][0]).isdisjoint(panel["ports"][1])
    lo, hi = obs["control"]["ppm"]
    assert lo < 6000000 / 7 < hi < 860000


def test_side_angles_and_resolution():
    data = json.loads((m.HERE / "record.json").read_text())

    def direction(i, j):
        row = data["traces"][f"{i} sees {j}"]
        p = [float(F(s)) for s in row["sides"]]
        assert min(abs(x) for x in p if x) > 6e-5
        u = sum(x * cos(k * pi / 3) for k, x in enumerate(p))
        v = sum(x * sin(k * pi / 3) for k, x in enumerate(p))
        assert u * u + v * v > 1e-6
        return atan2(v, u)

    # One direction from each local axis, built from side amplitudes.
    err = 2 * asin(6e-9 / 1e-3)
    for case in data["survivors"]:
        o, a, b = [case[k] for k in ("centre", "turn", "outer")]
        angles = [
            acos(cos(direction(x, y) - direction(x, z)))
            for x, y, z in ((o, a, b), (a, o, b), (b, a, o))
        ]
        phi, alpha, beta = angles
        assert abs(alpha - pi / 2) < 1e-12
        assert abs(tan(phi) * tan(beta) - float(F(case["lapse"]))) < 1e-12
        # Hyperbolic cosine law even with an imperfect right angle.
        p, t, w = (x + err for x in angles)
        assert max(p, w) < pi / 2
        assert cos(t) + cos(p) * cos(w) > 0
        assert sin(p) * sin(w) / (cos(t) + cos(p) * cos(w)) < 0.858


def test_focused_and_vacuum():
    # q²=U²=1-k r² + h r⁴, a=1, b=2. Integrate after x = cos t.
    u = 0.5
    for k, h in [(0.0, 0.0), (1 / 9, 0.0), (1 / 9, 0.01)]:

        def f(r):
            return 1 - k * r * r + h * r**4

        def azimuth(t):
            x = cos(t)
            return sin(t) / sqrt(f(1) - x * x * f(1 / x))

        opening = quad(azimuth, 0, acos(u))[0]
        assert isclose(opening, acos(sqrt((u * u - h) / (1 - h))), abs_tol=1e-10)
        e = u * u * f(2) / f(1)
        if h:
            assert opening > acos(u) + 0.008
            continue
        assert isclose((u * u - e) / (1 - e), k, abs_tol=1e-12)
        q = tan(opening) * tan(asin(sqrt(e)))
        assert isclose(q, sqrt(f(2)), abs_tol=1e-12)
        if k:
            radial = quad(lambda r: 1 / f(r), 0, 2)[0] * q
            assert isclose((q * acosh(1 / q) / radial) ** 2, k)
            assert isclose(acosh(1 / q), atanh(2 * sqrt(k)))
