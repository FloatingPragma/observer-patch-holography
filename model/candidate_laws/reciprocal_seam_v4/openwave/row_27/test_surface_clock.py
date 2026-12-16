"""Independent signed turns, exact leg taps and a held change of aperture."""

from fractions import Fraction as Q
from itertools import combinations, pairwise, permutations, product
import json
from math import acos, cos, pi, sqrt
import numpy as np

from . import surface_clock as s


def test_receipt_and_first_products():
    old = json.loads(s.OUT.read_text())
    fresh = json.loads(json.dumps(s.report()))
    assert abs(old["one_home_plane"]["AB"] - fresh["one_home_plane"]["AB"]) < 1e-13
    _, chart, _, tags, bank = s.f.apparatus()
    for key in ("primary", "changed"):
        panel = old[key]
        assert panel["solution"] == fresh[key]["solution"]
        v = bank[[tags.index(tuple(a)) for a in panel["ports"]]]
        # Exact incidence on the sphere, cover all unordered pairs.
        legs = {}
        for order in ((0, 1, 2, 3), (0, 2, 1, 3)):
            for pair, leg in s.f.legs(chart, v[list(order)]).items():
                a, b = (s.NAMES[order[s.NAMES.index(x)]] for x in pair)
                legs[a, b] = legs[b, a] = (leg["first"] // 2, Q(leg["tap"]))
        for home, row in panel["records"].items():
            for mirrors, entry in row.items():
                current = fresh[key]["records"][home][mirrors]
                assert (
                    current["onset"] == entry["onset"]
                    and current["phases"] == entry["phases"]
                )
                assert abs(current["coefficient"] - entry["coefficient"]) < 2e-14
                wanted = Q(0)
                for via in permutations(mirrors):
                    path = (home, *via, home)
                    t, z = 0, Q(1)
                    for a, b in zip(path[:-1], path[1:], strict=True):
                        lag, coeff = legs[a, b]
                        t += lag
                        z *= coeff
                    assert t == entry["onset"]
                    wanted += z
                assert abs(float(wanted) - entry["coefficient"]) < 2e-14
                assert abs(wanted) > Q(24, 10**8)


def test_actual_buffer_and_full_sphere():
    reg, chart, c, tags, bank = s.f.apparatus()
    ports = s.f.PORTS
    rows = bank[[tags.index(x) for x in ports]].toarray().astype(float)
    ids = [chart.index[tuple(sorted(x))] for x in ports]
    direction = np.array([1 if i < j else -1 for i, j in ports])
    area = np.array(chart.areas, float)
    # A to C,D to A. Independent launch signs cancel a nonzero held background.
    clocks = np.array(list(product(range(3), range(3))))
    signs = np.array(list(product((-1, 1), repeat=3)))
    flux = np.tile(rows[0], (72, 1)).T * np.tile(signs[:, 0], 9)
    e = np.zeros((len(chart.seams), 72))
    wide = json.loads(s.OUT.parent.parent.joinpath("row_26/wide_push.json").read_text())
    law = wide["trials"][0]["end"]["live"]
    for i, j, value in reg["fixed"]:
        e[chart.index[min(i, j), max(i, j)]] = value if i < j else -value
    for cut, (i, j) in enumerate(pairwise(reg["holders"])):
        value = 4 * sum(law[cut + 1 :]) - 2
        e[chart.index[min(i, j), max(i, j)]] = value if i < j else -value
    pending = np.zeros((2, 72))
    out = []
    for t in range(1, 9):
        flux -= c.T @ e / 3
        e += c @ (flux / (3 * area[:, None]))
        read = direction[:, None] * e[ids]
        pending += read[2:]
        fire = np.repeat(clocks, 8, axis=0).T == t % 3
        flux += rows[2:].T @ (pending * fire * np.tile(signs[:, 1:].T, 9))
        pending[fire] = 0
        out.append(read[0].reshape(9, 8) @ signs.prod(axis=1) / 8)
    np.testing.assert_allclose(out[:-1], 0, rtol=0, atol=2e-13)
    assert np.flatnonzero(abs(out[-1]) > 1e-7).tolist() == [0, 8]
    np.testing.assert_allclose(sum(out[-1]), 16 / 66430125, rtol=0, atol=2e-13)


def test_plane_control_and_spherical_alternative():
    old = json.loads(s.OUT.read_text())
    legs = old["primary"]["solution"]["legs"]
    r = old["one_home_plane"]["AB"]
    lag = old["one_home_plane"]["lag_A"]
    sites = np.array([[0, sqrt(r * r - 1)], [-1, 0], [1, 0], [-5 / 4, sqrt(63) / 4]])
    d = np.linalg.norm(sites[:, None] - sites[None, :], axis=2)
    np.testing.assert_allclose(2 * d[0, 1:] + lag, [4, 4, 6], atol=1e-13, rtol=0)
    np.testing.assert_allclose(
        [d[1, 2], d[1, 3], d[2, 3]], [2, 2, 3], atol=1e-13, rtol=0
    )
    assert d[1, 0] < 1.1 and d[1, 2] == 2
    unit = np.vstack([np.eye(3), [-1 / sqrt(2), 0, -1 / sqrt(2)]])
    for i, j in combinations(range(4), 2):
        assert (
            abs(4 / pi * acos(unit[i] @ unit[j]) - legs[s.NAMES[i] + s.NAMES[j]])
            < 1e-13
        )
    assert old["changed"]["solution"]["legs"] == {**legs, "CD": 2}
    assert abs(cos(pi / 4 * legs["CD"])) > 0.70

    # One extra latency at each sender and each serviced mirror, with
    # independently calibrated slot waits still subtracted.
    x = 1 / (sqrt(2 + sqrt(3)) - 1)
    delay = 2 - x
    fake = x * np.array([[-0.5, 0], [0, sqrt(3) / 2], [0.5, 0], [0, 1 + sqrt(3) / 2]])
    for i, j in combinations(range(4), 2):
        assert (
            abs(
                np.linalg.norm(fake[i] - fake[j])
                + delay
                - legs[s.NAMES[i] + s.NAMES[j]]
            )
            < 1e-13
        )
    for panel, contrast in (("primary", 1), ("changed", 0)):
        a = old[panel]["records"]["A"]
        assert a["CD"]["onset"] - a["BD"]["onset"] == contrast
