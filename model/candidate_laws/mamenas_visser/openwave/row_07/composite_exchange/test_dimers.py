import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_07.composite_exchange.measure import (
    PARITIES,
    coefficient,
    dimer_pair,
    faces,
    gram_table,
    lane_maps,
    tables,
)


def test_same_internal_and_whole_parities_are_distinct():
    maps = lane_maps()
    for a, b in PARITIES:
        psi = dimer_pair(a, b)
        x = psi.reshape(2, 2, 2, 2)
        np.testing.assert_allclose(x.swapaxes(0, 2), a * x)
        np.testing.assert_allclose(x.swapaxes(1, 3), b * x)
        expected = np.vdot(x, x.transpose(1, 0, 3, 2)).real
        for arm, sign in (("native", 1), ("record", 0), ("joint_phase", -1)):
            np.testing.assert_allclose(
                coefficient(tables(gram_table(maps, psi), arm)),
                sign * expected,
                rtol=0.0,
                atol=1e-12,
            )


def test_both_paths_are_disjoint_native_and_both_objects_have_tethers():
    from model.executable_model import cell

    a, b = faces()
    assert set(a).isdisjoint(b)
    edges = set(cell().seams)
    assert all(tuple(sorted((a[i], b[i]))) in edges for i in (0, 1))
