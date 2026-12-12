"""Read the two gradients directly from the two pulsed returns."""

import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.virial.total.survey import survey

HERE = Path(__file__).resolve().parent


def test_returns():
    data = json.loads((HERE.parents[1] / 'readings.json').read_text())
    result = survey()['contrasts']
    archived = json.loads((HERE / 'gradients.json').read_text())['contrasts']
    scale = data['scale']
    g = np.array(data['ports']['pilot_bins']) / scale
    q = np.array([1, 4])
    phase = np.outer(g, q)
    reader = phase[:, None, :] * np.sin(phase[:, None, :] *
                                      np.array([1, 2])[None, :, None] / 18) / 2
    assert abs(np.linalg.inv(reader)).sum(axis=2).max() < 4.13e6
    for key in ('same_weak_light', 'same_work'):
        raw = np.array(data['rows'][key]['return_bins'])
        y = raw @ [-1, 1, 1, -1] / (2 * scale)
        x = np.linalg.solve(reader, y[:, :, None])[:, :, 0]
        for field, weights, tol in [('time_weights', [1, 1], 1e-6),
                                    ('log_overlap_weights', [1, 16], 8.5e-6)]:
            np.testing.assert_allclose(result[key][field], archived[key][field],
                                       rtol=0, atol=2e-10)
            np.testing.assert_allclose(-0.5*x @ weights, result[key][field],
                                       rtol=0, atol=tol)
