from collections import Counter
from fractions import Fraction as F
import json
from math import asin, atan2, cos, cosh, degrees, pi, sin, sinh, sqrt

from model.candidate_laws.reciprocal_seam.openwave.row_28.sky_angles import measure as m


def recorded():
    return json.loads((m.HERE / "readings.json").read_text())


def test_replay():
    data = recorded()
    assert json.loads(json.dumps(m.measure())) == data
    assert len(data["lines"]) == 24 and not data["middle_has_observer0"]
    assert sum(data["tally"].values()) == 24 * 92
    assert data["tally"]["boundary"] == 3
    assert "boundary" not in data["disjoint_seams"]
    assert sum(data["disjoint_seams"].values()) == 2032
    for hit, report in zip(data["matches"], data["repeats"], strict=True):
        assert hit["stations"] == report["line"]
        assert sorted(hit["source_overlap"]) == [0, 1, 1]
        assert [r[0] for r in report["other"] if r[2] == hit["cosh"]] == [hit["source"]]
        assert hit["cosh"] == "5/3" and hit["shift_squared"] == "16/9"


def test_source_control():
    data = recorded()
    for hit in data["matches"]:
        lo, md, hi = hit["stations"]
        far = lo if hit["source"] == 13 else hi
        arms = {
            r["aux"]: r for r in data["controls"] if r["stations"] == hit["stations"]
        }
        assert arms[-1]["squared_norm"] == arms[1]["squared_norm"]
        assert arms[-1]["radial_fraction_squared"] == "12/7"
        assert arms[1]["radial_fraction_squared"] == "4/9"
        assert arms[2]["kind"] == "flat" and arms[3]["kind"] == "below one"
        assert arms[0]["readings"] == hit["readings"]
        for strength, arm in arms.items():
            assert arm["cosh"] == str(F(5, 3 + strength))
            for i, r, r0 in zip(
                hit["stations"], arm["readings"], hit["readings"], strict=True
            ):
                if i != far:
                    assert r == r0
                    continue
                p = list(map(F, r["sides"]))
                assert r["t"] == 1 and Counter(p) == Counter(
                    [F(1, 9), F(3 + strength, 45), 0, 0, 0, 0]
                )
                cols = data["stations"]
                assert cols["5"]["corners"] == 30 and cols[str(md)]["corners"] == 6
                assert cols["5"]["shared"][str(hit["source"])] == 3
                assert cols["5"]["shared"]["0"] == 1


def test_reciprocal_geometry():
    triangles = {tuple(t["vertices"]): t["traces"] for t in recorded()["triangles"]}
    for base, G in [((41, 16, 19), 7 / 9), ((41, 19, 16), 7 / 9), ((16, 15, 38), 1)]:
        rows = triangles[base]
        angles = []
        for r in rows:
            p = [float(F(x)) for x in r["sides"]]
            # Rebuild the direction without the integer moment algorithm.
            u = sum(x * cos(i * pi / 3) for i, x in enumerate(p))
            v = sum(x * sin(i * pi / 3) for i, x in enumerate(p))
            assert sqrt(u * u + v * v) >= 1 / 9
            angles.append(atan2(abs(v), u))
        a, b, c = angles
        assert abs((cos(c) + cos(a) * cos(b)) / (sin(a) * sin(b)) - G) < 1e-14
        if G < 1:
            max_error = 6 * degrees(asin(6e-6 * 9))
            assert max_error < 0.019
            assert degrees(sum(angles)) - 180 - max_error > 13.15


def test_known_geometry():
    # Independent forward construction by a Lorentz boost of a homogeneous sky vector.
    for theta in (0.34, 2.27):
        for s in (0.55, 0.999, 1):
            for d in (0.15, 1.1):
                rows = []
                for shift in (-d, 0, d):
                    x = s * cos(theta) * cosh(shift) - sinh(shift)
                    y = s * sin(theta)
                    rows.append(dict(moment=[F(x * sqrt(3)), F(y)]))
                _, v = m.decode(rows)
                assert abs(float(F(v["cosh"])) - cosh(d)) < 1e-12
                assert abs(float(F(v["radial_fraction_squared"])) - s * s) < 1e-12

    def trial(*values):
        return m.decode([dict(moment=[x, 1]) for x in values])[0]

    assert trial(3, 1, -1) == "flat"
    assert trial(2, 0, -2).startswith("axial")
    assert trial(1, -1, F(-13, 3)) == "boundary"
    assert trial(-1, 1, 3) == "wrong direction"
