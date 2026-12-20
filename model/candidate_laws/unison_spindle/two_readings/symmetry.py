"""Test reciprocal correlations after unknown fixed changes at both instruments."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from . import phase, study

RECEIPT = Path(__file__).with_suffix('.json')
# In row order (11, 12, 21, 22), x^T J x is twice the determinant.
J = np.eye(4)[::-1]*[1., -1., -1., 1.]


def test_pair(matrices, covariance):
    """Lower bound the residual for every allowed, unknown symmetric representation."""
    if matrices is None or np.linalg.matrix_rank(covariance) != 4:
        return dict(status='unresolved')
    r = np.asarray(matrices).reshape(8, 4)
    first = r[0].reshape(2, 2)
    sign = int(np.linalg.slogdet(first)[0])
    radius = np.linalg.svd(first, compute_uv=False)[1]
    error = float(radius**2/np.linalg.eigvalsh(covariance)[-1])
    # Whiten each measured row. The unknown normal transforms d -> L^T d.
    inverse = np.linalg.inv(np.linalg.cholesky(covariance))
    t = r@inverse.T
    f = inverse@J@inverse.T
    f *= sign/np.linalg.norm(f, 2)
    trial = t.T@t-np.arange(4097)[:, None, None]*f
    lower = np.linalg.eigvalsh(trial)[:, 0]
    k = int(lower.argmax())
    score = max(0., float(lower[k]))
    return dict(status='graded', sign=sign, error=error, sign_tail=float(chi2.sf(error, 4)),
                multiplier=k, score=score, direction_tail=float(chi2.sf(score, 8)))


def analyse(local, rotated):
    for key in ('manifests', 'complete', 'omitted'):
        study.compare(local[key], rotated[key])
    spatial = rotated['spatial']
    out = {}
    for key, data in [('local', local['local']), ('electric', rotated['electric']),
                      ('transfers', rotated['transfers'])]:
        out[key] = test_pair(data.get('projections'), np.eye(4))
    for key in ('original', 'aligned'):
        out[key] = test_pair(spatial.get(key, {}).get('values'), spatial.get('covariance'))
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--register', action='store_true')
    args = parser.parse_args()
    result = analyse(json.loads(study.RECEIPT.read_bytes()), json.loads(phase.RECEIPT.read_bytes()))
    if args.register:
        with RECEIPT.open('x', encoding='utf8', newline='\n') as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write('\n')
    else:
        study.compare(result, json.loads(RECEIPT.read_bytes()))
    for name, value in result.items():
        print(name, value)
