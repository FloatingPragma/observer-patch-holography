"""Recover the fractional charge from the pre-electric port currents, exactly."""

from __future__ import annotations

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import sympy as sp

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from model.experiments.joined_seam.program_turn import single_word
from ...row_01.regional_moments import calibrated_turns
from ....electric import CHARGE_THIRDS

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
if not __debug__:
    raise RuntimeError("Scientific verification requires Python assertions; omit -O and PYTHONOPTIMIZE.")


def zero(matrix):
    return matrix.applyfunc(sp.simplify) == sp.zeros(*matrix.shape)


def balanced_programmes():
    """Trace balance on every two-bank sign menu at fixed physical exposure."""
    theta = sp.Symbol('theta', real=True)
    z = sp.Symbol('z', nonzero=True)  # exp(i theta/2)
    balanced, unbalanced = [], []
    for signs in product((-1,1), repeat=10):
        sign_sum = sum(signs)
        negative = signs.count(-1)
        physical_exposure = 2*sp.pi*negative+theta*sign_sum
        # Every complete orthonormal bank has state-independent return modulus c^4.
        # Removing c^8 from the two-bank return gives these diagonal exponents
        # in a common basis. The determinant formula is independent of both bases.
        exponent = [signs[k]+signs[5+k]-sign_sum for k in range(5)]
        determinant = sp.prod(z**n for n in exponent)
        assert sp.cancel(determinant-z**(-4*sign_sum)) == 0
        generator_trace = sp.Rational(1,2)*sum(exponent)
        assert generator_trace == -2*sign_sum
        timing_delta = sp.simplify(physical_exposure.subs(theta,sp.pi/2)-
                                   physical_exposure.subs(theta,sp.pi/3))
        assert (timing_delta == 0) == (sign_sum == 0)
        mask = sum((s==1)*2**j for j,s in enumerate(signs))
        if sign_sum == 0:
            assert physical_exposure == 10*sp.pi and generator_trace == 0
            balanced.append(mask)
        else:
            assert generator_trace != 0
            unbalanced.append({'mask':mask,'signSum':sign_sum,'trace':str(generator_trace),
                               'exposureDifference':str(timing_delta)})
    assert len(balanced) == 252 and len(unbalanced) == 772
    # Conjugating either bank by an arbitrary unitary does not change its
    # determinant. This exact nontrivial orthogonal witness also checks that
    # the matrix-product implementation agrees when the two banks do not commute.
    rotation = sp.eye(5)
    rotation[0,0]=rotation[3,3]=sp.Rational(3,5)
    rotation[0,3]=-sp.Rational(4,5)
    rotation[3,0]=sp.Rational(4,5)
    assert rotation.T*rotation == sp.eye(5) and rotation.det() == 1
    tested=[]
    for mask in (balanced[0],balanced[73],balanced[-1],unbalanced[0]['mask'],unbalanced[381]['mask']):
        signs = [1 if mask & (1<<j) else -1 for j in range(10)]
        a,b = signs[:5],signs[5:]
        first = sp.diag(*(z**(s-sum(a)) for s in a))
        second = rotation*sp.diag(*(z**(s-sum(b)) for s in b))*rotation.T
        assert sp.cancel((second*first).det()-z**(-4*sum(signs))) == 0
        tested.append(mask)
    return {'signMenusChecked':1024,'balancedMenus':252,'unbalancedMenus':772,
            'balancedSignMasks':balanced,'changedBankBasisMasksChecked':tested,
            'nativeOneContactDeterminant':'c^4 exp(-2 i epsilon theta)',
            'twoBankReturnModulusForEveryInput':'c^8',
            'normalizedDeterminant':'exp(-2 i theta sum(epsilon))',
            'physicalExposure':'2 pi n_minus + theta sum(epsilon)',
            'fixedExposureImplication':'constant exposure at two unequal strengths forces sum(epsilon)=0, determinant one and trace-zero tangent',
            'minimality':'one five-stock bank has odd sign sum and cannot meet this strength-independent exposure condition; two complete banks are the smallest nonempty menu',
            'unbalancedControls':unbalanced[:3],
            'scope':'complete two-bank contacts; each sign is implemented by theta or 2pi-theta; no additional strength-dependent padding',
            'selectionEvidence':'PROGRAM_TURN.md specifies the same total exposure in every armed and idle word and five waits of each sign. This argument uses that clock task for every balanced sign layout.'}


def run(write=False):
    frames = oriented_cell_frames()
    v, w = [f / sp.sqrt(sp.simplify((f[:,0].T*f[:,0])[0])) for f in frames]
    assert zero(v*sp.ones(12,1)) and zero(w*sp.ones(12,1))
    assert zero(v*v.T-4*sp.eye(3)) and zero(w*w.T-4*sp.eye(3))
    assert zero(v*w.T)
    # Pairing common antipodes cancels every odd weighted quadratic moment.
    opposite = []
    for p in range(12):
        matches = [j for j in range(12) if zero(v[:,j]+v[:,p]) and zero(w[:,j]+w[:,p])]
        assert len(matches) == 1
        opposite.append(matches[0])
    sigma = (sp.Matrix([[0,1],[1,0]]), sp.Matrix([[0,-sp.I],[sp.I,0]]), sp.diag(1,-1))
    h, weights = [], []
    for p in range(12):
        a, b = v[:,p], w[:,p]
        x,y,z = a
        cross = sp.Matrix([[0,-z,y],[z,0,-x],[-y,x,0]])
        colour = (sp.eye(3)-a*a.T-sp.I*cross)/2
        weak_projector = (sp.eye(2)+sum((b[i]*sigma[i] for i in range(3)),sp.zeros(2)))/2
        assert zero(colour*colour-colour) and sp.simplify(sp.trace(colour)) == 1
        assert zero(weak_projector*weak_projector-weak_projector) and sp.simplify(sp.trace(weak_projector)) == 1
        current = sp.diag(colour,-weak_projector)
        assert sp.simplify(sp.trace(current)) == 0
        h.append(current)
        weights.append(sp.Rational(1,12)-b[2]/4)
    q = sum((weight*current for weight,current in zip(weights,h)),sp.zeros(5)).applyfunc(sp.simplify)
    expected = sp.diag(sp.Rational(1,3),sp.Rational(1,3),sp.Rational(1,3),0,-1)
    assert zero(q-expected)
    mean_current = sum(h,sp.zeros(5)).applyfunc(sp.simplify)
    dipole_current = sum((w[2,p]*h[p] for p in range(12)),sp.zeros(5)).applyfunc(sp.simplify)
    assert mean_current == sp.diag(4,4,4,-6,-6)
    assert dipole_current == sp.diag(0,0,0,-2,2)
    alpha,beta,weak_unit = sp.symbols('alpha beta e', real=True)
    weak_fit = sp.solve((-6*alpha-2*beta,-6*alpha+2*beta+weak_unit),(alpha,beta))
    assert weak_fit == {alpha:weak_unit/12,beta:-weak_unit/4}
    assert sp.simplify((4*alpha).subs(weak_fit)-weak_unit/3) == 0
    _, _, native_table = calibrated_turns()
    derived_table = [0]+[int(3*q[j,j]) for j in range(5)]+[int(3*sp.trace(q[3:5,3:5]))]
    assert derived_table == native_table == list(CHARGE_THIRDS)
    # This uniqueness proof needs no 1/3 target in a fitting procedure.
    a, unit = sp.symbols('a unit', real=True)
    solution = sp.solve(sp.Eq(3*a+0-unit,0),a)
    assert solution == [unit/3]
    # Colour invariance and the two weak calibration values alone do not fix a.
    alternative = sp.diag(1,1,1,0,-1)
    assert sp.trace(alternative) == 2
    programme = single_word()
    archived_programme = json.loads((ROOT/'model/experiments/joined_seam/program_turn_records.json').read_text())
    assert programme == archived_programme['one_word_exact_outcomes']
    bank_clock = balanced_programmes()
    paths = [ROOT/'model/experiments/joined_seam/current_epoch.py',
             HERE.parent.parent/'row_01/regional_moments.py',
             HERE.parents[2]/'SPEC.md', HERE.parents[2]/'electric.py',
             ROOT/'model/experiments/joined_seam/program_turn.py',
             ROOT/'model/experiments/joined_seam/PROGRAM_TURN.md']
    result = {
        'exactFrameIdentities': ['zero first moments','unit diagonal Gram','second moments 4 I',
                                'mixed second moment zero','common antipodes'],
        'nativeRankOnePortCurrents': 12,
        'eachFiveLevelCurrentTrace': '0',
        'calibrationWeights': '1/12 - fast_frame_z/4',
        'weakOnlyCalibration': {'weightFamily':'alpha + beta fast_frame_z',
            'constantCurrent':list(map(str,mean_current.diagonal())),
            'dipoleCurrent':list(map(str,dipole_current.diagonal())),
            'fittedReadings':['-6 alpha - 2 beta = 0','-6 alpha + 2 beta = -e'],
            'solution':{'alpha':'e/12','beta':'-e/4'},'colourPrediction':'4 alpha = e/3',
            'colourDatumInFit':False,'axisScope':'any unit weak calibration axis; frame second moments give the same colour scalar'},
        'exactElectricGenerator': [str(q[j,j]) for j in range(5)],
        'sevenStockChargeThirdsDerived': derived_table,
        'uniqueness': 'colour scalar a, weak values 0 and -e, trace zero imply a=e/3',
        'wholeColourControlTraceInWeakUnits': 2,
        'nativeContactProgrammeRealization': programme,
        'programmeScope': 'Ten partial-swap and programme-return contacts give the balanced P-Q response on the successful branch, with every first refusal retained. The oriented two-bank selection is a declared apparatus construction.',
        'independentClockTaskTraceBalance': bank_clock,
        'ancestry': [
            {'commit': '4f0dc084', 'path': 'model/candidate_laws/reciprocal_seam/SPEC.md',
             'role': 'rank-one P-Q port response and native 3+2 code specified before electric seam adoption'},
            {'commit': '45e50136', 'path': 'model/candidate_laws/reciprocal_seam/openwave/row_01/regional_moments.py',
             'role': 'geometric electric analyzer and table reconstruction before electric seam adoption'},
            {'commit': '161baf82', 'path': 'model/candidate_laws/reciprocal_seam/electric.py',
             'role': 'electric law imports calibrated charge spectrum and uses its termwise difference'},
        ],
        'sourceInputs': ['three-colour plus two-weak carried code',
                         'two complete programme banks, physical contact exposure independent of strength, no successful-branch strength-dependent pause',
                         'rank-one P-Q member of that native return-programme family',
                         'colour-invariant electric direction within the port-current span',
                         'upper weak zero and lower weak -e calibration',
                         'electric seam records this calibrated current'],
        'conclusion': 'The one-third value is forced on this registered response and calibration. It is not an independent fractional-charge fit parameter.',
        'boundary': 'The source construction declares the port response and electric identification. This proof does not derive them from overlap consistency alone.',
        'sourceSha256': {str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in paths},
    }
    target = HERE/'source-ancestry.json'
    if write:
        target.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert result == json.loads(target.read_text()), 'Source ancestry differs from the retained result.'
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='Regenerate the exact source receipt explicitly.')
    run(parser.parse_args().write)
