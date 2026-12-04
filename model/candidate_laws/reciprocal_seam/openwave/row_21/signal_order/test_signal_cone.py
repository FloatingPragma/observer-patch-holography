import json
from math import pi, sin, sinh

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_21.signal_order import signal_cone as cone


def test_weighted_growth_generator_on_every_native_port():
    owners, peers, h = cone.aperture()
    m = h.tocoo()
    assert h.shape == (768, 768)
    for source in (cone.SENDER, cone.RECEIVER):
        dist = cone.shell_distance(peers, source)
        d = np.repeat([dist.get(a, 0) for a in owners], 12)
        for mu in (.125, 1., 2.5):
            # Hermitian part of -i W H W^-1, with W diagonal and positive.
            f = np.exp(mu*(d[m.row]-d[m.col]))
            real_generator = -.5j * m.data * (f - 1/f)
            row_norm = np.bincount(m.row, abs(real_generator), minlength=h.shape[0])
            assert np.count_nonzero(row_norm)
            np.testing.assert_allclose(row_norm.max(), .5*sinh(mu), atol=1e-14)
            nonzero = abs(real_generator) > 0
            assert np.unique(m.row[nonzero]).size == nonzero.sum()


def test_optimized_detector_bound_and_two_native_launches():
    record = json.loads(cone.OUT.read_bytes())
    assert cone.matches(cone.OUT, cone.result())
    assert record["registered_marginals"] == 38
    for threshold in record["first_radius_with_at_most_one_percent_chance_of_any_click"]:
        r, t = threshold["radius"], threshold["exposure"]
        grid_error = .5/cone.GRID
        assert cone.SHOTS*(cone.tail_bound(r, t)+grid_error) <= .01
        assert cone.SHOTS*(cone.tail_bound(r-1, t)+grid_error) > .01
        mu = np.linspace(.001, 6, 4096)
        sampled_min = np.exp(min((-2*mu*r + t*np.sinh(mu)).min(), 0.))
        np.testing.assert_allclose(cone.tail_bound(r, t), sampled_min, rtol=1e-5, atol=1e-15)
    for panel in record["full_aperture_releases"]:
        assert panel["reachable_owners"] > 2
        for bank in panel["shell_banks"]:
            r, t = bank["minimum_owner_distance"], bank["exposure"]
            bound = cone.tail_bound(r, t)
            assert bank["computed_probability_1e12"] <= bank["analytic_ceiling_1e12"]
            assert bank["arrived"]/cone.SHOTS <= bound + cone.RADIUS
    for row in record["interface_current_banks"]:
        sign = row["receiver_to_source_amplitude_imaginary_sign"]
        for t, count in zip((0, pi/6, pi/2), row["receiver_clicks_at_0_pi_over_6_pi_over_2"], strict=True):
            assert abs(count/cone.SHOTS - (1+sign*sin(t))/2) <= cone.RADIUS
