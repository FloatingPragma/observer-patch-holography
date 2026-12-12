"""Independent area, common-edge, and sign controls for the two sky charts."""

import json

from mpmath import mp

from . import read


def test_receipt():
    assert read.record() == json.loads((read.HERE / "record.json").read_bytes())


def test_solid_angles():
    with mp.workdps(65):
        tri = read.roots()
        for d in range(4):
            sub = read.descend([d], tri, True)
            total = sum(read.omega(read.descend([e], sub, True)) for e in range(4))
            assert abs(read.omega(sub) - total) < 100 * mp.eps
        assert read.check_geometry() > mp.mpf("1.14498")


def test_sectors():
    with mp.workdps(65):
        a, b, c = [mp.eye(3)[:, i] for i in range(3)]
        v, w = read.roots()[:2]
        t = mp.mpf("0.31")
        first = read.balanced((1 - t) * a + t * b)
        second = read.balanced(t * a + (1 - t) * b)
        # Both adjacent faces see the same side point with the same edge
        # parameter. Swapping the endpoints reverses that parameter.
        assert (
            abs(sum(p * q for p, q in zip(first, w, strict=True)) - read.dot(second, v))
            < 100 * mp.eps
        )
        assert abs(mp.det(mp.matrix([list(x) for x in (v, w, first)]))) < 100 * mp.eps
        # Differentiate the chart at interior points of the three sectors.
        for u, v in [(0.1, 0.4), (0.5, 0.2), (0.3, 0.5)]:

            def chart(x, y):
                return read.balanced(a * x + b * y + c * (1 - x - y))

            p = chart(mp.mpf(u), mp.mpf(v))
            dx = [
                mp.diff(lambda x: chart(x, mp.mpf(v))[i], mp.mpf(u)) for i in range(3)
            ]
            dy = [
                mp.diff(lambda y: chart(mp.mpf(u), y)[i], mp.mpf(v)) for i in range(3)
            ]
            assert (
                abs(mp.det(mp.matrix([list(p), dx, dy])) - 2 * mp.pi / 5)
                < 10000 * mp.eps
            )


def test_opposite_records():
    r = json.loads((read.HERE / "record.json").read_bytes())
    for mode in r["home_trials"].values():
        assert mode["retained"]["u"] == mode["other"]["u"] == 0.5
        assert mode["retained"]["v"] == [-x for x in mode["other"]["v"]]
        assert abs(mode["odd_and_retained"] + mode["odd_and_other"] - 0.25) < 1e-9
    assert r["odd_contrast"] > 2 * 0.00011
