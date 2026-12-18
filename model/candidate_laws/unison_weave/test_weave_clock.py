"""Independent checks on received Weave words. No new settlements."""
import json
from unittest.mock import patch

import numpy as np
from scipy.linalg import expm

from ..chime import ports, sphere
from ..unison import versions
from ..unison_dwell.read import receive
from . import clock, law


def test_chronological_against_factored_probabilities():
    key = 'L1-8302'
    manifest = json.loads((law.HERE/'manifest.json').read_bytes())
    log, tape, signs, _ = receive(law.HERE/'records'/key)
    with patch.object(versions, 'THETA', np.nan):
        data = clock.unpack(key, manifest)
    # Advance each local hand at the start of each write, with an off-grid angle.
    angle = -0.71345
    phase = np.diag([1, 1, 1, np.exp(-1j*angle), np.exp(-1j*angle)])
    n = len(log['faces'])
    psi = np.tile(law.PLUS, (n, 1))
    codes = sphere._codes(log).reshape(n, -1, 3)
    visits, pairs, edge, labels = law.setup(log)
    predicted = []
    for t, mark in enumerate(signs):
        psi = psi @ phase
        for (i, j), k in zip(pairs, edge, strict=True):
            turn = (tape['lo'][t, k]-tape['hi'][t, k])/np.sqrt(12)
            u = expm(1j*turn*ports.H[labels[k]])
            psi[i] = u @ psi[i]
            psi[j] = u.conj().T @ psi[j]
            word = int(codes[i, t, visits[i].index(j)])
            before, other, after = word//27, word//9 % 3, word//3 % 3
            if abs(before-other) == 1 and before != after:
                psi[[i, j]] = psi[[j, i]]
        for i in np.flatnonzero(mark):
            predicted.append(abs(psi[i, 0]+(-1j)**(i%2)*psi[i, 3])**2/2)
            psi[i] = law.PLUS
    np.testing.assert_allclose(clock.probability(data, angle), predicted, rtol=0, atol=2e-13)
    np.testing.assert_allclose(clock.probability(data, angle+2*np.pi), predicted, rtol=0,
                               atol=2e-13)
    np.testing.assert_array_equal(data.plus, signs[signs != 0] > 0)


def test_received_scores_and_training_boundary():
    saved = json.loads((law.HERE/'clock.json').read_bytes())
    ledger = json.loads((law.HERE/'hands.json').read_bytes())
    with patch.object(clock, 'fit', wraps=clock.fit) as fitted:
        observed = clock.run()
    fitted.assert_called_once()
    result = observed['calibration']
    assert result['best'] == saved['calibration']['best']
    assert result['retained_grid_ranges'] == saved['calibration']['retained_grid_ranges']
    assert result['singular_values'][1] > 1
    assert len(fitted.call_args.args[0].age) == observed['train']['n'] == 1165
    assert observed['held']['n'] == 12312
    for key in ('train', 'held', 'shorter', 'held_within_train_age', 'held_beyond_train_age'):
        for model, logp in observed[key]['logp'].items():
            np.testing.assert_allclose(logp, saved[key]['logp'][model], rtol=0, atol=1.e-8)
    for trial in ledger['trials']:
        score = observed['trials'][trial['key']]
        expected = trial['groups']['all']['models']['full']['logp']
        np.testing.assert_allclose(score['logp']['nominal'], expected, rtol=0, atol=1.e-8)
        assert score['receipts'][0]['active_sha256'] == trial['digest']
