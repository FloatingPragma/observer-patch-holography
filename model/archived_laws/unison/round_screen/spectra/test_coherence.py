import json
from pathlib import Path
import numpy as np

from model.candidate_laws.unison.round_screen.spectra import coherence, continuity


def test_free_forecast_and_disrupted_held_phase():
    t = np.arange(1, 204)
    theta = np.array([.28, .33, .49])
    k = (2*np.sin(theta/2)/coherence.H)**2
    A = np.array([.7, .2, 1.3])
    B = np.array([-.4, .9, -.2])
    phase = theta * np.arange(len(t)+1)[:, None]
    pos = (A*np.sin(phase) + B*np.cos(phase))/np.sqrt(k)
    rate = np.diff(pos, axis=0)/coherence.H
    close = pos[1:]*np.sqrt(k)
    X = np.stack([rate, close])
    Y = X.copy()
    Y[:, len(t)//2:] *= -1
    scores, _ = coherence.forecast(np.stack([X, Y]), theta)
    assert np.isclose(scores[0], 1.) and scores[1] < 0
    assert np.allclose(continuity.phasors(k, rate, close, [slice(101), slice(101, 152), slice(152, 203)]),
                       (B+1j*A)/(2*np.sqrt(k)))


def test_noise_calibration():
    k = np.array([.42])
    drive = np.array([[1.8]])
    x = coherence.reference(k, drive, np.random.default_rng(13), 60000)[:, :, 0, 0]
    h, s = coherence.H, coherence.S
    a = -h*k[0]/2
    p_var = 1.5*(1+a*a)+s*k[0]/4
    expected = np.sqrt(k[0])*(1.5*a+h*p_var)
    assert np.isclose(x[:, 0].mean(), 1.8, atol=.03)
    assert np.isclose(x[:, 0].var(), p_var+1/(2*s), atol=.04)
    assert np.isclose(np.cov(x.T)[0, 1], expected, atol=.04)


def test_quadrature_nodes_and_amplitude_drift():
    w, grid = continuity.rule()
    harmonics = np.column_stack(grid)
    np.testing.assert_allclose(harmonics.conj().T @ (w[:, None]*harmonics),
                               np.eye(25), atol=2e-14)
    z = np.array([1., 1., 1.125])[:, None]
    x = {i: z*grid[i][:, i] for i in range(5)}
    A = continuity.extend(x, (1, 1))
    assert np.all(A[:, 0] == 0) and np.linalg.norm(A[:, 1:]) > .1
    assert np.allclose(continuity.compare(A), [0, 1.125**2-1])
    B = continuity.extend(x, (0, 0, 0, 0))
    assert np.allclose(continuity.compare(B), [0, 1.125**4-1])


def test_run_inventory():
    d = Path(__file__).parent
    forecasts = json.loads((d/'coherence.json').read_text())
    assert len(forecasts['runs']) == 20
    assert forecasts['successes'] <= forecasts['eligible']
    assert forecasts['inverted'] == 0
    assert forecasts['injected'] >= .95 * forecasts['eligible']
    transferred = json.loads((d/'continuity.json').read_text())
    assert len(transferred['runs']) == 8
    rows = [x for r in transferred['runs'] for x in r['results']]
    assert len(rows) == transferred['tests']
    assert all(x['passed'] == (x['input_forecasts'] and max(x['relative_errors'])<=.25)
               for x in rows)
