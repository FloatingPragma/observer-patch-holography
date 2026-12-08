"""Independent source audit: all ten-contact sign menus, complete native instruments.

Uses the 25-dimensional swap Hamiltonian directly, rather than the producer's
one-bank formula. Source-frame projectors set one ray in each complete bank.
Every first-refusal outcome is retained and tested as a matrix effect.
"""

import argparse
from hashlib import sha256
from itertools import product
import gzip
import json
from pathlib import Path
import sys

import numpy as np
import scipy
from scipy.linalg import expm
import sympy as s

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / 'model/executable_model/carrier.py').is_file())
sys.path.insert(0, str(ROOT))
from model.experiments.joined_seam.current_epoch import oriented_cell_frames

if not __debug__:
    raise RuntimeError('The independent scientific audit requires assertions; omit -O.')


def same(left, right, path='root'):
    """Allow numerical-library rounding, but no missing branches or changed choices."""
    if isinstance(left, dict):
        assert isinstance(right, dict) and left.keys() == right.keys(), path
        for key in left:
            same(left[key], right[key], path + '.' + key)
    elif isinstance(left, list):
        assert isinstance(right, list) and len(left) == len(right), path
        for i, (a, b) in enumerate(zip(left, right)):
            same(a, b, path + '[' + str(i) + ']')
    elif isinstance(left, float):
        assert isinstance(right, (int, float)) and abs(left-right) < 1e-11, path
    else:
        assert left == right, path


def main(write=False):
    # Symbolic operator eigenvalues: a matched programme ray has amplitude1;
    # the four perpendicular rays have amplitude c/z^epsilon.
    z = s.Symbol('z', nonzero=True)
    c = (z + 1 / z) / 2
    for epsilon in (-1, 1):
        K = s.diag(1, *([c / z**epsilon] * 4))
        assert s.cancel(K.det() - c**4 * z**(-4 * epsilon)) == 0
    theta = s.Symbol('theta', real=True)
    clock_counts = []
    for positives in range(11):
        T = positives * theta + (10 - positives) * (2 * s.pi - theta)
        assert s.simplify(s.diff(T, theta) - (2 * positives - 10)) == 0
        if s.diff(T, theta) == 0:
            assert T == 10 * s.pi
            clock_counts.append(positives)
    assert clock_counts == [5]

    # Two complete block-preserving banks containing the actual native-port
    # weak Q ray and colour P ray, respectively. Completion changes no determinant.
    frame, fast = oriented_cell_frames()
    a, b = (np.array(M[:, 0].evalf(), complex).ravel() for M in (frame, fast))
    a /= np.linalg.norm(a); b /= np.linalg.norm(b)
    x, y, zz = a
    cross = np.array([[0,-zz,y],[zz,0,-x],[-y,x,0]])
    P = (np.eye(3) - np.outer(a, a) - 1j * cross) / 2
    pauli = np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
    Q = (np.eye(2) + np.einsum('i,ijk->jk', b, pauli)) / 2
    _, colour_frame = np.linalg.eigh(P)
    _, weak_frame = np.linalg.eigh(Q)
    first = np.eye(5, dtype=complex)
    first[3:, 3:] = weak_frame[:, [1,0]]
    second = np.eye(5, dtype=complex)
    second[:3, :3] = colour_frame[:, [2,0,1]]
    assert np.max(np.abs(first.conj().T @ first - np.eye(5))) < 1e-12
    assert np.max(np.abs(second.conj().T @ second - np.eye(5))) < 1e-12
    assert np.max(np.abs(np.outer(first[3:,3], first[3:,3].conj()) - Q)) < 1e-12
    assert np.max(np.abs(np.outer(second[:3,0], second[:3,0].conj()) - P)) < 1e-12

    swap = np.zeros((25,25), complex)
    for i,j in product(range(5), repeat=2):
        swap[5*j+i, 5*i+j] = 1
    H = (np.eye(25) - swap) / 2
    I = np.eye(5)
    numerical = []
    leaves = []
    for angle in (0.37, 1.19):
        cosine = np.cos(angle / 2)
        target_weight = cosine**16
        operators = {}
        primitive_residual = 0.0
        for bank, basis in enumerate((first, second)):
            for anchor in range(5):
                u = basis[:,anchor]
                for epsilon in (-1,1):
                    physical_wait = angle if epsilon == 1 else 2*np.pi-angle
                    native = expm(-1j * physical_wait * H)
                    maps = []
                    for outcome in range(5):
                        v = basis[:,outcome]
                        K = np.kron(I,v.conj()[None,:]) @ native @ np.kron(I,u[:,None])
                        maps.append(K)
                    completeness = sum(K.conj().T @ K for K in maps)
                    primitive_residual = max(primitive_residual,float(np.max(np.abs(completeness-I))))
                    analytic = np.exp(-1j*epsilon*angle/2) * (
                        cosine*I + 1j*np.sin(epsilon*angle/2)*np.outer(u,u.conj()))
                    assert np.max(np.abs(maps[anchor]-analytic)) < 1e-12
                    operators[(bank,anchor,epsilon)] = maps
        worst_effect = worst_success = worst_det = 0.0
        least_unbalanced_separation = 2.0
        balanced = 0
        for signs in product((-1,1), repeat=10):
            prefix = I.copy()
            effect = np.zeros((5,5), complex)
            refusal_weights = []
            elapsed = 0.0
            for slot,epsilon in enumerate(signs):
                bank,anchor = divmod(slot,5)
                maps = operators[(bank,anchor,epsilon)]
                elapsed += angle if epsilon == 1 else 2*np.pi-angle
                for outcome,K in enumerate(maps):
                    if outcome == anchor:
                        continue
                    leaf = K @ prefix
                    leaf_effect = leaf.conj().T @ leaf
                    assert np.linalg.eigvalsh(leaf_effect).min() > -1e-13
                    weight = float(np.trace(leaf_effect).real/5)
                    assert weight >= -1e-13
                    refusal_weights.append([slot,outcome,weight])
                    effect += leaf_effect
                prefix = maps[anchor] @ prefix
            success_effect = prefix.conj().T @ prefix
            success = float(np.trace(success_effect).real/5)
            effect += success_effect
            worst_effect = max(worst_effect,float(np.max(np.abs(effect-I))))
            worst_success = max(worst_success,float(np.max(np.abs(success_effect-target_weight*I))))
            assert abs(sum(w for _,_,w in refusal_weights)+success-1) < 1e-11
            normalized = prefix / cosine**8
            determinant = np.linalg.det(normalized)
            expected_det = np.exp(-2j*angle*sum(signs))
            worst_det = max(worst_det,float(abs(determinant-expected_det)))
            matched = abs(elapsed-10*np.pi) < 1e-11
            assert matched == (sum(signs)==0)
            if matched:
                balanced += 1
                assert abs(determinant-1) < 1e-11
            else:
                least_unbalanced_separation = min(least_unbalanced_separation,float(abs(determinant-1)))
            leaves.append({'theta':angle,'signs':list(signs),'elapsed':elapsed,
                           'success':success,'firstRefusals':refusal_weights,
                           'normalizedDeterminant':[float(determinant.real),float(determinant.imag)]})
        assert balanced == 252 and worst_effect < 1e-11 and worst_success < 1e-11 and worst_det < 1e-11
        numerical.append({'theta':angle,'signWords':1024,'balancedWords':balanced,
                          'completeLeavesPerWord':41,'successProbabilityForEveryInput':target_weight,
                          'maximumPrimitiveCompletenessError':primitive_residual,
                          'maximumCompleteTreeError':worst_effect,
                          'maximumUniformSuccessError':worst_success,
                          'maximumDeterminantError':worst_det,
                          'leastUnbalancedDeterminantDistanceFromOne':least_unbalanced_separation})
    raw=json.dumps(leaves,separators=(',',':')).encode()
    encoded=gzip.compress(raw,mtime=0)
    result={'source':'native H=(I-S)/2 on two five-line stocks; direct scipy expm and every programme outcome',
            'reviewBase':'b9a1a5f7feaaf03cb658448feadc738e427e72f1',
            'ldcAcquisitionPin':'f83aeb4904beaea38672b5a3d8ba7ace2b48e734',
            'programmeDeclarationCommit':'4f0dc0847d8df5ded7025698ce2cc5f6282ca6aa',
            'auditProducerSha256':sha256(Path(__file__).read_bytes()).hexdigest(),
            'sourceSha256':{name:sha256((ROOT/name).read_bytes()).hexdigest() for name in (
                'model/experiments/joined_seam/current_epoch.py',
                'model/experiments/joined_seam/program_turn.py',
                'model/experiments/joined_seam/PROGRAM_TURN.md',
                'model/candidate_laws/reciprocal_seam/electric.py')},
            'numericalLibraries':{'numpy':np.__version__,'scipy':scipy.__version__,'sympy':s.__version__},
            'symbolicContactDeterminant':'c^4 z^(-4 epsilon), z=exp(i theta/2)',
            'symbolicWordDeterminant':'det U=z^(-4 sum epsilon)',
            'clockConstraint':'T=m_plus theta+m_minus(2pi-theta); fixed10pi in the ten-contact class implies m_plus=m_minus=5',
            'noAdditionalPauseOrCompensation':'An explicit frozen menu premise; not a theorem about arbitrary controllers',
            'finiteChecks':numerical,'totalWords':2048,'totalLeaves':2048*41,
            'rawLeavesSha256':sha256(raw).hexdigest(),'compressedLeavesSha256':sha256(encoded).hexdigest(),
            'compressedBytes':len(encoded),
            'conclusion':'Within the recorded complete two-bank fixed-exposure service, trace balance follows from the clock task; no fractional-charge coefficient enters the derivation.'}
    target = HERE/'row12_two_bank_review.json'
    leaf_target = HERE/'row12_two_bank_leaves.json.gz'
    if write:
        leaf_target.write_bytes(encoded)
        target.write_text(json.dumps(result,indent=2)+'\n')
    else:
        retained = json.loads(target.read_text())
        archived = leaf_target.read_bytes()
        decompressed = gzip.decompress(archived)
        assert sha256(archived).hexdigest() == retained['compressedLeavesSha256']
        assert sha256(decompressed).hexdigest() == retained['rawLeavesSha256']
        assert len(archived) == retained['compressedBytes']
        same(leaves, json.loads(decompressed))
        # The retained archive is byte-bound above; numerical reproduction is
        # checked branch by branch at 1e-11, allowing library-level rounding.
        exact_fields = set(result) - {'rawLeavesSha256','compressedLeavesSha256',
                                     'compressedBytes','numericalLibraries'}
        same({k:result[k] for k in exact_fields},{k:retained[k] for k in exact_fields})
    print(json.dumps({'verified':True,'words':result['totalWords'],
                      'completeLeaves':result['totalLeaves'],
                      'balancedMenusPerAngle':252,'finiteChecks':numerical},indent=2))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='Explicitly regenerate the retained independent receipt.')
    main(parser.parse_args().write)
