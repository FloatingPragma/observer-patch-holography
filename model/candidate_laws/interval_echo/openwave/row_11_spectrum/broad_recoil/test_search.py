from collections import Counter
import json

import numpy as np
import pytest

# The sparse basis is compiled with numba, which the model test environment does not install.
pytest.importorskip("numba")

from ..mobile_bound import sector as native
from . import basis, search
from .measure import DRESSINGS, LENGTHS, STRENGTHS


def test_entire_plan_fits_proved_domain():
    cases = search.plan(LENGTHS, DRESSINGS, STRENGTHS)
    assert len(cases) == len(set(cases)) == 64
    for length, defects, kappa in cases:
        assert length >= defects + 4 and defects % 2 == 1
        center, ceiling = search.center_and_ceiling(defects, kappa)
        assert center > ceiling


def test_projected_broad_apertures_cover_untruncated_native_result():
    n, d, kappa = 15, 5, 8
    rows = []
    search.compute(n, d, kappa, 3000, 12, lambda: 100, rows.append)
    final = rows[-1]
    assert final['done'] and final['solved_orbits'] < final['all_orbits']
    actual0, v0, _, center = native.eigenpair(n, d, kappa, 0)
    assert final['rest']['offset_interval'][0] <= actual0 <= final['rest']['offset_interval'][1]
    words = np.array(native.orbits(n, d)[0])
    ports = np.arange(n)
    for row in final['momenta']:
        m = row['mode']
        actual, moving, _, _ = native.eigenpair(n, d, kappa, m)
        low, high = row['recoil']
        assert low <= actual - actual0 <= high
        phase = 2 * np.pi * m / n
        shell = ((center + actual)**2 - (center + actual0)**2) / (4 * np.sin(phase / 2)**2)
        lo, hi = row['shell_speed_squared']
        assert lo <= shell <= hi
        actions = dict(
            phase_ramp=np.exp(-1j * phase * ((words - 1) @ ports)),
            vacancy_flag=(words[:, -ports % n] == 0) @ np.exp(-1j * phase * ports) / n,
        )
        for detector, action in actions.items():
            observed = row['detectors'][detector]
            actual_p = abs(v0[0])**2 / n * abs(np.vdot(moving, action * v0))**2
            lo, hi = observed['ideal_rate_interval']
            assert lo <= actual_p <= hi
            totals = Counter(sum(pair) for pairs in observed['clock']['counts_by_time'] for pair in pairs)
            assert len(totals) == 1
        assert row['no_intervention_line_rate'] == 0


def test_complete_frontier_at_capacity_boundary():
    # Stop during construction of a new layer. Every emitted interior column
    # still has its exact neighboring word, including outside the Ritz span.
    n, d = 15, 5
    masks, ends, complete = basis.decompose(n, d, 120, 15)
    assert not complete and len(masks) == ends[-1]
    size = int(ends[-2])
    graph = basis.columns(masks, size, n, d)
    assert np.max(graph[0]) < ends[-1]
    a, b = search.center_and_ceiling(d, 8)
    assert basis.operator(graph, len(masks), n, 3, 8, a).shape == (ends[-1], size)
    assert a > b


def test_disjoint_forecast_can_be_serialized():
    rows = []
    search.compute(15, 3, 4, 3000, 12, lambda: 100, rows.append)
    assert any(not mode['one_cosine_compatible'] for mode in rows[-1]['momenta'][1:])
    for checkpoint in rows:
        json.dumps(checkpoint, allow_nan=False)
