"""Read-only, standard-library headline check for the fractional-character evidence."""

from __future__ import annotations

import cmath
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(raw):
    return sha256(raw).hexdigest()


def main():
    manifest = HERE/'MANIFEST.sha256'
    checked = 0
    for line in manifest.read_text().splitlines():
        expected, name = line.split('  ',1)
        path = (HERE/name).resolve()
        require(path.is_relative_to(HERE), 'Manifest path leaves the evidence directory.')
        require(digest(path.read_bytes()) == expected, f'Changed artifact: {name}')
        checked += 1
    receipt = json.loads((HERE/'receipt.json').read_text())
    source = json.loads((HERE/'source-ancestry.json').read_text())
    verified = json.loads((HERE/'verification.json').read_text())
    lean = json.loads((HERE/'lean-verification.json').read_text())
    require(verified['receiptSha256'] == digest((HERE/'receipt.json').read_bytes()), 'Verification belongs to another acquisition.')
    require(lean['returncode'] == 0 and lean['sourceSha256'] == digest((HERE/'ChargeCalibration.lean').read_bytes()), 'Lean proof differs from checked source.')
    q = [Fraction(x) for x in source['exactElectricGenerator']]
    require(q[:3] == [q[0]]*3 and q[3:] == [0,-1] and sum(q) == 0, 'Charge calibration premises differ.')
    require(q[0] == Fraction(1,3), 'The trace-free calibrated source does not give one third.')
    allowed = []
    for signs in product((-1,1),repeat=10):
        if sum(signs) == 0:
            require(signs.count(-1) == 5, 'Balanced exposure is not 10 pi.')
            allowed.append(sum((s==1)*2**j for j,s in enumerate(signs)))
    clock = source['independentClockTaskTraceBalance']
    require(allowed == clock['balancedSignMasks'] and len(allowed) == 252, 'Balanced sign menu differs.')
    compressed = (HERE/'branches.json.gz').read_bytes()
    raw = gzip.decompress(compressed)
    require(digest(compressed) == receipt['branchArtifact']['compressedSha256'], 'Compressed branch custody fails.')
    require(digest(raw) == receipt['branchArtifact']['uncompressedSha256'], 'Full branch custody fails.')
    branches = json.loads(raw)['records']
    complete = 0
    for cohort in branches:
        require([b['outcome'] for b in cohort['branches']] == [0,1,'refused'], 'A complete outcome is absent.')
        require(abs(sum(b['probability'] for b in cohort['branches'])-1) < 2e-12, 'Outcome weights do not sum to one.')
        for branch in cohort['branches']:
            d = 2*cohort['referenceDim']
            rho = branch['density']
            require(len(rho) == 2*d*d, 'Retained field-reference density has the wrong dimension.')
            trace = sum(rho[2*(i*d+i)] for i in range(d))
            require(abs(trace-branch['probability']) < 2e-12, 'Branch trace and recorded weight differ.')
            require(branch['journal'][-1]['outcome'] == branch['outcome'], 'Final record is not the branch outcome.')
            complete += 1
    require(complete == verified['completeBranches'] == receipt['counts']['branches'] == 342, 'Complete branch count differs.')
    held = []
    for panel in receipt['records']:
        if not panel['admitted']:
            continue
        shift,n,theta = panel['circuit']['shift'],panel['n'],panel['theta']
        visibility = Fraction(n-abs(shift),n) if panel['coherent'] else Fraction(int(shift==0))
        prediction = float(visibility)*cmath.exp(-1j*shift*theta)
        observed = complex(*panel['observedCharacter'])
        require(abs(observed-prediction) < 2e-12, f"Character mismatch: {panel['id']}")
        if panel['id'].startswith('held-stock'):
            held.append({'stock':panel['circuit']['stock'],'visibility':str(visibility),
                         'rawQuadratures':panel['observedCharacter'],
                         'normalizedQuadratures':[observed.real/float(visibility),observed.imag/float(visibility)]})
    result = {'allChecksPassed':True,'filesHashChecked':checked,'exactColourCharge':'1/3',
              'balancedTwoBankMenus':252,'panels':receipt['counts']['panels'],
              'nativeColumnApplications':receipt['counts']['coherentLiftNativeColumnApplications'],
              'completeBranches':complete,'independentCoarsenedEndpointChecks':verified['independentCoarsenedEndpointChecks'],
              'maximumIndependentMatrixResidual':verified['maximumMatrixResidual'],
              'leanTheorems':len(lean['theorems']),'heldComparisons':held,
              'sourceScope':'registered 3+2 response; two complete banks; matched contact exposure; no strength-dependent successful-branch pause',
              'apparatus':'commissioned coherent controller and finite field reference',
              'claim':'finite fractional electric character; no compact topological invariant or unique quark-species claim'}
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
