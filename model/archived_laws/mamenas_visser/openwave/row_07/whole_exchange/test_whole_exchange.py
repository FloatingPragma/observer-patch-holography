"""Independent checks of the transport observable and both permutation lifts."""
from itertools import permutations

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_07.whole_exchange import exchange
from model.candidate_laws.mamenas_visser.openwave.row_07.whole_exchange.__main__ import (
    PORTS, load_sources,
)
from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.instrument import source
from model.experiments.mamenas_visser_family_measurements.rest_mass import __main__ as rest


def test_nonzero_native_pulse_is_compensated_on_the_full_enrolled_triplet():
    excerpt, contrast, _ = load_sources()
    for p in PORTS:
        _, _, modes, _, _ = source(excerpt, p, contrast)
        s = rest.sphere.first_word(excerpt)[p]
        tri = exchange.face(p)
        for edge in exchange.LOCAL_EDGES:
            e = tuple(tri[k] for k in edge)
            reference = exchange.reference_rotation(e, s, contrast)
            assert np.linalg.norm(reference - np.eye(3)) > 1e-3
            pulse = exchange.local_pulse(tri, edge, modes, s, contrast)
            np.testing.assert_allclose(pulse, np.eye(27), rtol=0, atol=2e-13)
            raw = law.seam_kraus(e, contrast)[s][3*s:3*s+3, 3*s:3*s+3]
            np.testing.assert_allclose(reference, raw, rtol=0, atol=2e-13)


def test_route_on_every_word_and_exterior_closed_exchange_under_every_frame_order():
    pair = exchange.sources()["two_identical"]
    for order in permutations(range(3)):
        for edges in (exchange.LOCAL_EDGES, exchange.LOCAL_EDGES[::-1]):
            ordinary = np.eye(27)
            exterior = np.eye(27)
            for edge in edges:
                ordinary = exchange.permutation(edge) @ ordinary
                exterior = exchange.permutation(edge, True, order) @ exterior
            for a, b, c in exchange.WORDS:
                moved = ordinary @ exchange.ket((a, b, c))
                np.testing.assert_array_equal(moved, exchange.ket((b, a, c)))
            np.testing.assert_array_equal(exterior @ pair, -pair)
            np.testing.assert_array_equal(exterior @ exterior, np.eye(27))
            one = exchange.sources()["one_shared"]
            np.testing.assert_array_equal(exterior @ one, one)


def test_bell_reader_ignores_third_site_and_limits_local_products():
    home = exchange.bells()
    assert exchange.double_bell_probability(home) == 1
    assert exchange.double_bell_probability(home, True) == 0.25
    displaced_blank = np.roll(home.reshape(3, 3, 3, 4), 1, axis=2).reshape(27, 4)
    assert exchange.double_bell_probability(displaced_blank, True) == 0.25

    # Independent local complex unitaries include leakage from the circular pair.
    rng = np.random.default_rng(712047)
    for _ in range(10):
        factors = [np.linalg.qr(rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3)))[0]
                   for _ in range(3)]
        moved = np.kron(np.kron(factors[0], factors[1]), factors[2]) @ home
        assert exchange.double_bell_probability(moved, True) <= 0.25 + 1e-13

    swapped = exchange.permutation((0, 1)) @ home
    assert exchange.double_bell_probability(swapped, True) == 1
    assert exchange.double_bell_probability(swapped) == 0.25


def test_ordinary_transfer_agrees_with_registered_six_level_changed_law():
    excerpt, contrast, _ = load_sources()
    p = 4
    sites = exchange.face(p)
    _, _, modes, _, _ = source(excerpt, p, contrast)
    a, b = sites[:2]
    K = law.seam_kraus((a, b), contrast)
    occupied = rest.sphere.first_word(excerpt)[p]
    rays = np.zeros((6, 3), dtype=complex)
    rays[3 * occupied:3 * occupied + 3] = modes
    # A generic coherent joint input includes relative phases between distinct labels.
    rng = np.random.default_rng(631)
    initial = rng.normal(size=9) + 1j*rng.normal(size=9)
    initial /= np.linalg.norm(initial)
    embed = np.kron(rays, rays)
    full = embed @ initial
    joint = np.outer(full, full.conj())
    actual = law.exchange_control(K, joint, weight=1)
    undo = exchange.reference_rotation((a, b), occupied, contrast).T
    detector = modes.conj().T @ undo
    read = np.zeros((3, 6), dtype=complex)
    read[:, 3 * occupied:3 * occupied + 3] = detector
    compare = np.kron(read, read)
    outcome = compare @ actual @ compare.conj().T
    predicted = initial.reshape(3, 3).T.reshape(9)
    np.testing.assert_allclose(outcome, np.outer(predicted, predicted.conj()), rtol=0, atol=2e-13)

