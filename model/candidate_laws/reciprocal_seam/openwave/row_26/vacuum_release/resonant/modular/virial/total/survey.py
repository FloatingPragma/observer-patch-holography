"""Contact and field work gradients of stationary opening comparisons."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...measure import preparations
from ...stress.measure import work

HERE = Path(__file__).resolve().parent


def survey():
    run, source_hash, edges, H, _ = work()
    direct = (HERE.parents[2] / 'readings.json').read_bytes()
    assert sha256(direct).hexdigest() == source_hash
    kernel = np.mean(json.loads(direct)['calibration']['kernel'])
    # Recover both transfer classes independently from recorded moves.
    X = np.zeros((5, 2, 10, 10))
    for move in json.loads(direct)['shell']['moves']:
        i, j = move['start'], move['end']
        if j is not None and i != j:
            e = edges.index(tuple(move['edge']))
            q = abs(move['write'])
            X[e, {1: 0, 4: 1}[q], i, j] = np.exp(-q*q*kernel/72)
    B = H.sum(0) - 52*np.eye(10)
    np.testing.assert_allclose(B, -X.sum((0, 1))/2, atol=1e-12)
    rho = dict(preparations(X.sum(0)))
    gaps = dict(collective=(rho['odd']-rho['even']) * (-2*B[0, 1]) /
                (5*(-2*B[0, 1]-2*B[0, 9])))
    for key in ('same_work', 'same_weak_light'):
        gaps[key] = rho[key]-rho['ordinary']
    out = {}
    for name, delta in gaps.items():
        np.testing.assert_allclose(B @ delta, delta @ B, atol=1e-13)
        np.testing.assert_allclose(delta.diagonal(), 0, atol=1e-14)
        x, y = np.einsum('eqij,ji->qe', X, delta)
        exposure, dressing = -(x+y)/2, -(x+16*y)/2
        np.testing.assert_allclose(np.einsum('eij,ji->e', H, delta),
                                   np.r_[exposure, np.zeros(5)], atol=1e-13)
        # Vary each stored contact overlap and add phase and support terms.
        # An opening expectation holds the preparation fixed.
        def changed(t, j):
            z = B.astype(complex) + t*np.diag(np.arange(10)**2)
            for i in range(10):
                for k in range(i):
                    if X[j, :, i, k].any():
                        q2 = 1 if X[j, 0, i, k] else 16
                        z[i, k] *= np.exp(t*(q2+1j))
                        z[k, i] = z[i, k].conjugate()
            return np.trace(delta @ z).real
        step = 1.e-5
        measured = [(changed(step, j)-changed(-step, j))/(2*step) for j in range(5)]
        np.testing.assert_allclose(measured, dressing, atol=1.e-8, rtol=0)
        if name == 'same_weak_light':
            np.testing.assert_allclose(dressing, 0, atol=1e-13)
            assert exposure.min() > 0.0016
        elif name == 'same_work':
            assert abs(exposure.sum()) < 1e-12 and dressing.max() < -0.01
        out[name] = dict(work=round(exposure.sum(), 11),
                         time_weights=exposure.round(11).tolist(),
                         log_overlap_weights=dressing.round(11).tolist(),
                         symmetric_check=np.round(measured, 11).tolist())
    return dict(run=run, source_sha256=source_hash, edges=edges[:5], contrasts=out)


if __name__ == '__main__':
    print(json.dumps(survey(), indent=2))
