import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from .__main__ import ACTIVE, EDGES, analyzers, basis, booking, output_law


def test_blind_clicks_against_two_port_exchange_and_native_controls():
    axes = basis()
    meters = np.array([analyzers(v) for v in axes])
    source = meters[0, 2]
    host = analyzers(np.array([1, 2, 3]) @ axes / np.sqrt(14))[2]
    source6, host6 = [np.pad(m, ((0, 3), (0, 3))) for m in (source, host)]
    pair = np.kron(source6, host6)
    _, weights = booking(source, host)
    for exchange in (False, True):
        full = sum(w * law.exchange_control(law.seam_kraus(EDGES[0], s), pair, int(exchange))
                   for w, s in zip(weights, (0, ACTIVE), strict=True))
        _, receiver = law.marginals(full)
        expected = np.trace(meters @ receiver[:3, :3], axis1=-2, axis2=-1).real
        stops, _ = output_law(source, host, exchange, meters)
        np.testing.assert_allclose(sum(stops[1].values()), expected, atol=2e-14)


def test_independent_axes_with_equal_overlap_are_indistinguishable_beyond_source_cut():
    axes = basis()
    meters = np.array([analyzers(v) for v in axes])
    host = analyzers((axes[0] + axes[1]) / np.sqrt(2))[2]
    a, _ = output_law(meters[0, 2], host, False, meters)
    b, _ = output_law(meters[1, 2], host, False, meters)
    for stop_a, stop_b in zip(a, b, strict=True):
        np.testing.assert_allclose(list(stop_a.values()), list(stop_b.values()), atol=2e-14)
