"""Independent eigenvector, finite preparation and held appointment checks."""

import json

import numpy as np

from . import shared_lapse as s


def contains(bounds, value):
    assert bounds[0] < value < bounds[1]


def test_registered_bins_and_electric_swap():
    ids, rail = s.rt.inputs()
    assert [ids[i] for i in (s.G, s.J)] == [1597177767, 1597177432]
    p, q = s.rt.codes(rail)
    assert p[0] == q[0] == s.G and p[-240055] == q[-133059] == s.J
    first, second = (s.release(t) for t in (False, True))

    def prices(item):
        sector, order = item
        return sector.electric[order]

    swap = [7, 1, 2, 3, 4, 5, 6, 0, 8, 9, 10]
    np.testing.assert_array_equal(prices(first)[swap], prices(second))
    u, v = s.step(), s.step(True)
    a, b = np.eye(11), np.eye(11)
    for _ in range(32):
        a, b = u @ a, v @ b
        np.testing.assert_allclose(a.diagonal()[swap], b.diagonal(), atol=2e-13, rtol=0)


def test_time_ratios_and_held_control():
    for r in (json.loads(s.OUT.read_text()), s.report()):
        assert r["inputs"] == s.rt.PINS and r["trial_digest"] == s.rt.TAGS
        assert r["simultaneous_failure"] < 0.000007
        for name in ("inferred", "face_5"):
            u = s.step(name == "face_5")
            eig, v = np.linalg.eig(u)
            order = np.argsort(np.angle(eig))
            z = eig[order]
            w = abs(v[[s.G, s.J]][:, order]) ** 2
            delay = s.waiting(z)
            assert len(delay) - 1 == r["maximum_preparation_delay"] == 288
            assert delay.min() >= 0
            ratios = z[:, None] / z[None, :]
            np.testing.assert_allclose(
                np.polynomial.polynomial.polyval(ratios, delay),
                np.eye(11),
                atol=2e-12,
                rtol=0,
            )
            row = r[name]
            for j, phase, ratio in [
                (5, "phase_G_J", "ratio_J_over_G"),
                (8, "second_phase_G_J", "second_line_J_over_G"),
            ]:
                angle = 3 * np.angle(z[j] / z[4])
                for interval in row[phase]:
                    contains(interval, angle)
                g, h = np.log(w[:, 4] / w[:, j])
                contains(row[ratio], g / h)
                if j == 5:
                    contains(row["G_elapsed"], angle / g)
                    contains(row["J_predicted"], angle / h)
                    if name == "inferred":
                        contains(r["held_J_elapsed"], angle / h)
                        contains(r["held_J_gap"], h)
            contains(
                row["J_self_at_three"], abs(np.linalg.matrix_power(u, 3)[s.J, s.J]) ** 2
            )
        assert (
            r["changes"]["ratio_J_over_G"][1]
            < 1.30
            < 3.6
            < r["changes"]["second_line_J_over_G"][0]
        )
        assert r["inferred"]["G_elapsed"][0] > r["held_J_elapsed"][1]
        free, marked = np.array(r["J_free_marked_hits"]) / r["J_attempts"]
        lo, hi = r["inferred"]["J_self_at_three"]
        assert (
            lo < free - r["J_error"] < free + r["J_error"] < hi < marked - r["J_error"]
        )


def test_gain_and_offset_and_wrong_stop():
    u = s.step()
    z, f = s.filters(u)
    origin = s.terminals(u, 4)
    later = s.terminals(u, 7)

    def read(x, y):
        return s.infer(z, f, x, y, sampled=False)

    base = read(origin, later)
    changed = read(0.07 + origin * [0.6, 0.8], 0.03 + later * [0.75, 0.4])
    for k in base:
        np.testing.assert_allclose(base[k], changed[k], rtol=0, atol=2e-11)
    # Desynchronize the second listener by an extra sweep.
    later[:, 1] = s.terminals(u, 8)[:, 1]
    phase = np.angle((f @ later)[s.KEYS.index(s.AB)] / (f @ origin)[s.KEYS.index(s.AB)])
    assert phase[1] - phase[0] > 0.21
