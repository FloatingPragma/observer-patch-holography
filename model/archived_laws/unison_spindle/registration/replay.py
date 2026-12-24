"""Check the charge forecasts by direct hand rotation in earliest service order."""
import argparse
import json
from pathlib import Path

import numpy as np

from ...chime import ports, sphere
from ...unison.candidate import appointments
from ...unison_loom import connection, reader
from .. import clock_trial as trial, trial_booking as booking
from . import calibrate, fresh, predict, terminal


def direct(info, tape, angles, *, doublet=0., common=0., scale=None, all_signs=False):
    """Use upper transaction words to recognize exchanges and the native link step."""
    grid = reader.layout(info)
    visits, pairs, order, _, _ = appointments(info)
    stages = sphere._layers(pairs, visits)
    words = sphere._codes(info).reshape(grid.n, -1, 3).astype(int)
    mesh = connection.Mesh(info)
    np.testing.assert_array_equal(grid.pair, mesh.ends)
    upper = words[grid.pair[:, 1], :, grid.slot[:, 1]].T
    f = upper//27-upper//3 % 3
    exchange = (f != 0) & ((upper//27+upper//9 % 3) % 2 == 1)
    w, basis = np.linalg.eigh((ports.H[1]+ports.H[ports.OPPOSITE[1]])[:3, :3])
    tick = np.zeros((len(angles), 5, 5), complex)
    tick[:, :3, :3] = (basis*np.exp(-1j*np.outer(angles[:, 0], w))[:, None, :])@basis.conj().T
    tick[:, 3:, 3:] = np.eye(2)*np.exp(-1j*angles[:, 1])[:, None, None]
    # Apply the optional reference changes at the actual exchange, on both paths.
    phase = np.ones((5, len(angles)), complex)*np.exp(-1j*np.asarray(common))
    phase[3:] *= np.exp(-1j*np.asarray(doublet))
    hand = np.tile(reader.RESET[None, :, None], (grid.n, 1, len(angles)))
    field = np.zeros((len(grid.pair), 5, 5), complex)
    answers = []
    stop = min(info['passes'], terminal.WIDTH)
    if scale is not None and scale.shape not in ((stop, grid.n), (stop, grid.n, len(angles))):
        raise ValueError('incomplete local clock assignment')
    for t in range(stop):
        if scale is None:
            hand = np.einsum('aij,nja->nia', tick, hand)
        else:
            # One field of durations, or a separate field for each trial.
            rates = scale[t].reshape(grid.n, -1, 1)*angles
            v = basis.conj().T@hand[:, :3]
            v *= np.exp(-1j*w[:, None]*rates[:, None, :, 0])
            hand[:, :3] = basis@v
            hand[:, 3:] *= np.exp(-1j*rates[:, None, :, 1])
        pulse = np.sqrt(connection.S)*(tape['lo'][t]-tape['hi'][t])/2
        v = np.expm1(1j*pulse)[:, None, None]
        port = np.eye(5)+v*ports.P[grid.port]+v.conj()*ports.Q[grid.port]
        if t == 0:
            link = port.copy()
        changed = np.zeros(grid.n, bool)
        for ids, i, j, _, _ in stages:
            edges = order[ids]
            a = port[edges]@hand[i]
            b = connection.adj(port[edges])@hand[j]
            moved = exchange[t, edges]
            changed[i[moved]] = changed[j[moved]] = True
            hand[i], hand[j] = a, b
            cross = link[edges[moved]]
            hand[i[moved]] = phase*(connection.adj(cross)@b[moved])
            hand[j[moved]] = phase*(cross@a[moved])
        code = words[:, t]
        ask = (code//27 != code//3 % 3).any(axis=1)
        if (changed & ~ask).any():
            raise ValueError('exchange without readout')
        ends = np.flatnonzero(ask if all_signs else (changed & (code[:, -1]//3 % 3 != 1)))
        z = np.where(ends % 2, -1j, 1)
        answers.append(abs(hand[ends, 0]+z[:, None]*hand[ends, 3])**2/2)
        hand[ask] = reader.RESET[:, None]
        link, field = mesh.step(link, field, f[t])
    return np.concatenate(answers)


def verify(base):
    frozen = json.loads((predict.HERE/'learned.json').read_bytes())
    angles = np.array([a for fit in frozen.values() for a in
                       [fit['angles'][:2], fit['constant']['angles']]])
    receipt = json.loads((predict.HERE/'predictions.json').read_bytes())
    path = base/'spindle'/'manifest.json'
    if booking.digest(path) != receipt['manifests']['spindle']:
        raise ValueError('wrong active records')
    counts, worst = 0, np.zeros(len(angles))
    for key, entry in json.loads(path.read_bytes()).items():
        info, tape, h = trial.read(base/'spindle', key, entry)
        d, tags = calibrate.records(info, tape, h)
        observed = d[tags[:, 1] != 0]
        if len(observed) != receipt['counts'][key]:
            raise ValueError('different charge panel')
        expected = np.stack([predict.predict(observed, x) for x in angles], axis=1)
        computed = direct(info, tape, angles)
        np.testing.assert_allclose(computed, expected, rtol=0., atol=1.e-6)
        worst = np.maximum(worst, abs(computed-expected).max(axis=0, initial=0.))
        counts += len(computed)
    return dict(n=counts, max_probability_difference=worst.tolist())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(verify(parser.parse_args().root), indent=2, allow_nan=False))
