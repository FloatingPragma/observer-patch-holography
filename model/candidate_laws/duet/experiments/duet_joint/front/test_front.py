from copy import deepcopy

import numpy as np
import pytest

from ...duet_watch.balance.check import redeemed
from . import read, run


def test_reports_predict_untouched_contacts_and_clocks():
    amounts = []
    settings = []
    for panel, survey in zip(read.records(), read.surveys(), strict=True):
        slots = [b["slots"] for b in panel["books"]]
        setting, checks = read.review(slots)
        site, deposit, label, w = setting
        settings.append(setting)
        faces = [b["faces"] for b in survey["books"]]
        calibration = read.check_clocks(setting, faces)
        assert w == redeemed(panel["books"]) == redeemed(survey["books"])
        amounts.append(w)
        if w == 0:
            assert setting == (None, None, None, 0) and calibration is None
            assert not np.asarray(slots)[:, :, :3].any()
        else:
            assert label == 1 and w + deposit == 20
            residual, fraction = read.origin_record(slots, site)
            assert residual[0] <= 0 <= residual[1] and fraction < 0.0045
            assert len(panel["transfers"]) == len(survey["transfers"]) == deposit
            assert calibration == ((20, 19, [site]) if deposit else (20, 20, []))
        if site is None:
            with pytest.raises(ValueError, match="Unresolved direction"):
                read.remote_scale(slots)
            continue
        assert site == panel["recipient"] == survey["recipient"]
        assert len(checks) == 14
        for d, n, _, hits, inward, outward in checks:
            assert all(hits) and not outward
            assert inward == (n == d + 1)
        location, p, bill = read.remote_scale(slots)
        assert location == site and p[0] <= read.RATES[label] <= p[1]
        assert list(range(int(np.ceil(bill[0])), int(bill[1]) + 1)) == [w]
        # Withhold every second arrival touching a home at depth 0 or 1.
        first, second = np.asarray(slots).transpose(1, 0, 2)[:2, :, :3].copy()
        outside = read.distance(site) >= 2
        second[~(outside[:, None] & outside[read.ADJ])] = -1
        assert read.fit(first, second) == [setting]
    assert sorted(amounts) == [0, 4, 8, 12, 16, 20]
    assert 6 * (60 + 1 + 28 + 1 + 3) < 1000
    damaged = deepcopy(slots)
    damaged[0][0][0] += 1
    with pytest.raises(ValueError, match="Incomplete detectors"):
        read.review(damaged)
    with pytest.raises(ValueError, match="Incomplete survey"):
        read.check_clocks(settings[-1], faces[:-1])


def test_origin_pointer_changes_the_second_arrivals_only():
    for i, held in enumerate((0, 4, 8, 12, 16)):
        site, rng = run.booking(i)
        sim, _, _ = run.prepare(held, site, rng)
        baseline = list(run.observations(sim))
        directions = sim.directions()
        observed = np.zeros((2, 20, 5))
        for home in range(20):
            x = np.zeros_like(directions, complex)
            x[home, 4] = 1
            for n in range(2):
                x = run.run.step(x, directions, run.run.twist(0))
                observed[n] += abs(x) ** 2 / 20
        np.testing.assert_allclose(observed[0].ravel(), baseline[0], rtol=0, atol=2e-15)
        far = read.distance(site) >= 2
        mask = far[:, None] & far[read.ADJ]
        p = read.RATES[1]
        a = p**2 / 6
        b = (p * (20 - held) / 128) ** 2
        ratio = 1 - 4 * a + 12 * a * a + (3 - 6 * a - 4 * b) ** 2
        np.testing.assert_allclose(
            observed[1, :, :3][mask] / observed[0, :, :3][mask],
            ratio,
            atol=2e-13,
            rtol=0,
        )


def test_recurrence_against_the_five_slot_exchange():
    # Calculations on the law. Check every possible location and two extreme splits.
    for site in range(20):
        d = read.distance(site)
        np.testing.assert_array_equal(np.bincount(d), [1, 3, 6, 6, 3, 1])
        for dep, w in [(1, 32), (32, 1), (8, 12)]:
            p = np.full(20, read.RATES[1])
            p[site] *= np.exp(-dep / 64)
            a = p[:, None] ** 2 * p[read.ADJ] / (3 * (p[:, None] + p[read.ADJ]))
            b = (p * w / 128) ** 2
            v = np.sqrt(np.column_stack([a, 1 - a.sum(axis=1) - b, b]))
            x = run.launch()
            steps = []
            for _ in range(5):
                x = run.run.step(x, v, run.run.twist(0))
                steps.append(abs(x[:, :3]) ** 2)
            for depth, n, inside, outside, pi, po in read.forecast(site, dep, 1, w):
                assert pi > po if n == depth + 1 else pi == po
                for mask, expected in [(inside, pi), (outside, po)]:
                    np.testing.assert_allclose(
                        steps[n - 1][mask], expected, atol=2e-15, rtol=0
                    )
