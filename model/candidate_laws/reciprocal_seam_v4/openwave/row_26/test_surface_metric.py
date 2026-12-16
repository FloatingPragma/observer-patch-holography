"""Independent retarded calculation and controls for the surface action."""

import json
from fractions import Fraction as F

from . import surface_metric as sm


def test_six_directions_and_forecasts():
    saved = json.loads(sm.OUT.read_text())
    assert json.loads(json.dumps(sm.report(), default=str)) == saved
    assert (
        saved["manifest"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    for row in saved["launches"]:
        m = row["m"]
        assert F(row["centre_response"]) == F(6403642 + 3898 * m + m * m, 59049)
        assert row["rings"] == [1, 6, 11, 17, 36, 52]
        q = row["recovery"]
        assert F(q["det2"]) == F(79, 9)
        assert F(q["det3"]) == F(-392 + 36 * m, 243)
        assert F(q["det6"]) < 0 and F(q["norm"]) < 121
        assert q["six"] == 6 * ["1/3"] and q["beta"] == 2 * ["1/3"]
        assert q["optical"] == row["electric_probe"] == ["1/9"] * 6
        assert row["optical_matrix"] == ["2/9", "-1/9", "2/9", "1/27"]


def test_retarded_without_forward_electric_updates():
    # Same sharp preparation. Propagate the dual face potentials by the scalar
    # second-order equation. Treat return as an external change of static flux.
    for row in json.loads(sm.OUT.read_text())["launches"]:
        p, _, e, pairs, f, _ = sm.setup(row["m"])
        g = p.chart
        distance = {f: 0}
        for k in range(5):
            for i in [i for i in distance if distance[i] == k]:
                for a, b in g.boundary[i]:
                    distance.setdefault(g.index[b, a], k + 1)
        assert len(distance) == len(g.area)
        base = e.copy()
        for (a, b), j in zip(pairs, (4, -4, 4), strict=True):
            base[a, b] += j
            base[b, a] -= j
        prev = now = {i: F() for i in distance}
        for k in range(6):
            if k == 3:
                base = e

            def field(d, base=base, now=now, g=g, k=k):
                if k == 0:
                    return base[d]  # the entire initial potential is zero
                return base[d] + now[g.index[d]] - now[g.index[d[::-1]]]

            assert [field(d) for d in sm.RIM] == list(map(F, row["rim"][k]))
            # Need exactly the inner 5-k rings, independent of any exterior.
            nxt = {
                i: 2 * now[i]
                - prev[i]
                - sum(field(d) for d in g.boundary[i]) / (9 * g.area[i])
                for i, depth in distance.items()
                if depth <= 5 - k
            }
            assert 3 * g.area[f] * (nxt[f] - now[f]) == F(row["centre"][k + 1])
            prev, now = now, nxt


def test_unknown_magnetic_gain_and_directional_control():
    rim, b, c, _, _ = sm.read(1)
    # Use unrelated gains on the two faces.
    q = sm.infer(rim, [7 * x for x in b], [x / 5 for x in c])
    assert q["six"] == [F(7, 3)] * 6 and q["beta"] == [F(1, 21), F(5, 3)]
    assert q["optical"] == [F(1, 9)] * 6 and q["third_KB"] == rim[3][4]
    # Independent electric-only pilots. Change a pair of opposite electric
    # couplings at the probe, keeping the registered flux and magnetic update.
    p, _, _, _, f, _ = sm.setup(0)
    g = p.chart
    edges = {tuple(sorted(d)) for bd in g.boundary for d in bd}
    for skew, rate in [(F(1), F(1)), (F(3, 2), F(1)), (F(1), F(1, 2))]:
        kernel = {}
        for a, b0 in edges:
            weight = skew if (a, b0) in sm.RIM[::3] or (b0, a) in sm.RIM[::3] else 1
            kernel[a, b0] = kernel[b0, a] = rate * weight / 3
        readings = []
        for i, j in enumerate(sm.neighbours(g)):
            # Opposite link is silent at launch and sees no signal from
            # the other side. Evaluate both contributions anyway.
            loop = set(g.boundary[j])

            def potential(face, rate=rate, kernel=kernel, loop=loop):
                return (
                    -rate
                    * sum(
                        kernel[d] * ((d in loop) - (d[::-1] in loop))
                        for d in g.boundary[face]
                    )
                    / (3 * g.area[face])
                )

            k = sm.neighbours(g)[(i + 3) % 6]
            readings.append(potential(f) - potential(k))
        v = sm.affine(readings)
        assert v[:3] == [rate**2 * x / 9 for x in (1 + skew, -1, 2)]
        assert v[-1] == rate**4 * (2 * skew + 1) / 81
