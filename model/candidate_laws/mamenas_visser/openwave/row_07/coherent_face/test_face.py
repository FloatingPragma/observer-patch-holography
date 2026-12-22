from itertools import product
import math

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_07.whole_exchange import exchange
from . import measure


def test_all_words_and_both_oriented_faces_have_the_return_map():
    occupied = [exchange.INDEX[a, b, 0] for a, b in product((1, 2), repeat=2)]
    source = np.eye(27)[:, occupied]
    swap = np.eye(4).reshape(2, 2, 4).swapaxes(0, 1).reshape(4, 4)
    for edges in (exchange.LOCAL_EDGES, exchange.LOCAL_EDGES[::-1]):
        tagged_site = next(i for i in edges[0] if i != 2)
        for graded, eta in ((True, -1), (False, 1)):
            for signs in measure.SIGNS:
                for angle in (0., .37, np.pi):
                    out = source.astype(complex)
                    for slot, (sign, edge) in enumerate(zip(signs, edges, strict=True)):
                        out = (out + sign * exchange.permutation(edge, graded=graded) @ out) / 2
                        if slot == 0:
                            out[measure.VACANCY[tagged_site], :] *= np.exp(1j * angle)
                    expected = (np.eye(4) + eta * swap * (signs[1] + math.prod(signs) * np.exp(1j * angle))) / 8
                    np.testing.assert_allclose(out[occupied, :], expected, atol=1e-12)


def test_closed_fringe_measures_the_internal_exchange_expectation():
    edges = exchange.LOCAL_EDGES
    xy = exchange.ket((1, 2, 0))
    yx = exchange.ket((2, 1, 0))
    for wave, target in ((xy, 0.), ((xy - yx) / np.sqrt(2), -1.), ((xy + yx) / np.sqrt(2), 1.)):
        for arm, eta in (("native", 1), ("exterior_lift", -1), ("location_record", 0)):
            values = [measure.census(edges, arm, j * np.pi / 2, wave) for j in range(4)]
            measured = measure.read_fringe(values, measure.one_hop_calibration(edges, arm == "exterior_lift"))
            np.testing.assert_allclose(measured, [target * eta, 0], atol=1e-12)


def test_two_distinct_slot_references_confirm_the_excursion_term():
    for edges in (exchange.LOCAL_EDGES, exchange.LOCAL_EDGES[::-1]):
        returned = measure.crossed_references(edges)[:, 1, :]
        np.testing.assert_allclose(returned[:, 0], 1 / 64)
        np.testing.assert_allclose(returned[:, 2], 1 / 256)
        np.testing.assert_allclose(returned[:, 3], 1 / 64)
