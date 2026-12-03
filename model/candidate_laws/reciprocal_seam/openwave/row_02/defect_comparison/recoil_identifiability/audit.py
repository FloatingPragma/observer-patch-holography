"""Fit a mass shell with a free momentum scale to two readings and predict a third."""
import argparse
import json
import math
import subprocess
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIXTURE = 4293383343
PRECISION = 10**9
REGISTERED_CASES = 1584


def signed_clock(counts, shots, tolerance):
    x, y = (2*h/shots - 1 for h in counts)
    bound = math.sqrt(2)*tolerance / math.hypot(x, y)
    if bound >= 1:
        raise ValueError("Clock supports all phases")
    return -math.atan2(y, x), math.asin(bound)


def measure(row, alpha=.01):
    # The selections are retrospective. Pay for all six quadratures in each
    # registered case, including cases whose values we never open.
    shots = row['shots']
    tol = 2 * math.sqrt(math.log(2*6*REGISTERED_CASES/alpha)/(2*shots))
    x, y = (2*h/shots-1 for h in row['translation'])
    ports = row.get('ports', 18)
    modes = [j for j in range(1-ports//2, ports//2+1)
             if abs(math.cos(math.tau*j/ports)-x) <= tol and abs(-math.sin(math.tau*j/ports)-y) <= tol]
    if modes != [row['mode']]:
        raise ValueError("The signed translation mode is ambiguous")
    early, early_uncertainty = signed_clock(row['early'], shots, tol)
    late, late_uncertainty = signed_clock(row['late'], shots, tol)
    ratio = row['lateExposure']/.25
    turns = round((ratio*early-late)/math.tau)
    unwrapped = late + turns*math.tau
    if abs(ratio*early-unwrapped) + ratio*early_uncertainty + late_uncertainty >= math.pi:
        raise ValueError("The two clock reads do not select a unique winding")
    low = (unwrapped-late_uncertainty)/row['lateExposure']
    high = (unwrapped+late_uncertainty)/row['lateExposure']
    # Enlarge the binary64 evaluation on both sides before exact rational algebra.
    return (Q(math.floor(low*PRECISION)-1, PRECISION), Q(math.ceil(high*PRECISION)+1, PRECISION))


def admissible_vertices(training):
    # x is rest energy, y=(cp per mode number)^2. A measured K interval
    # [l,h] imposes 2lx+l² <= j² y <= 2hx+h² throughout x,y >= 0.
    constraints = [(-1,0,0), (0,-1,0)]
    for j,(low,high) in training:
        if not 0 < low <= high:
            raise ValueError("Positive kinetic-energy intervals required")
        constraints.extend([(2*low,-j*j,-low*low), (-2*high,j*j,high*high)])
    (i,(low,_)),(j,(_,high)) = training
    if low/(i*i) <= high/(j*j):
        raise ValueError("These two measurements do not certify a bounded calibration polygon")
    vertices = set()
    for (a,b,c),(d,e,f) in combinations(constraints,2):
        determinant = a*e-b*d
        if determinant == 0:
            continue
        x = Q(c*e-b*f, determinant)
        y = Q(a*f-c*d, determinant)
        if all(l*x+m*y <= n for l,m,n in constraints):
            vertices.add((x,y))
    if not vertices:
        raise ValueError("Two training readings already contradict the shell")
    return sorted(vertices)


def predict(vertices, mode):
    # Sub- and superlevel sets of predicted K are half-planes. Extremal
    # values on this bounded polygon therefore occur at vertices.
    low, high = [], []
    for rest,scale in vertices:
        radicand = (rest*rest+mode*mode*scale)*PRECISION**2
        floor = math.isqrt(radicand.numerator//radicand.denominator)
        low.append(Q(floor,PRECISION)-rest)
        high.append(Q(floor+1,PRECISION)-rest)
    return min(low), max(high)


def report_interval(interval):
    return [math.floor(interval[0]*10**6)/10**6, math.ceil(interval[1]*10**6)/10**6]


def audit(collider):
    samples=json.loads(subprocess.check_output(['node',str(HERE/'replay.mjs'),str(collider)],text=True))
    output={}
    for instrument in ('exchange','dirac-heavy'):
        rows=[s for s in samples if s['instrument']==instrument]
        reads=[(s['mode'],measure(s)) for s in rows]
        fit=admissible_vertices(reads[:2])
        j,observed = reads[2]
        expected=predict(fit,j)
        accepted=expected[0]<=observed[1] and observed[0]<=expected[1]
        if accepted != (instrument=='dirac-heavy'):
            raise ValueError("The observed energy gives an unexpected held-mode verdict")
        if any(r['priorSingleSettingTestExcluded'] for r in rows):
            raise ValueError("The local shape test already excludes a selected comparison")
        if instrument=='dirac-heavy':
            rest=1.3
            gain=(.8*math.tau/18)**2
            if not all(l <= math.sqrt(rest*rest+j*j*gain)-rest <= h for j,(l,h) in reads):
                raise ValueError("Commissioned reference lies outside its clock readings")
        output[instrument]={
            'training_modes':[s[0] for s in reads[:2]], 'reserved_mode':j,
            'replays':[{'case':r['id'],'measurement_sha256':r['digest'],
                        'clock_interval':report_interval(k)} for r,(_,k) in zip(rows,reads)],
            'rest_interval_from_training':report_interval((min(x for x,_ in fit),max(x for x,_ in fit))),
            'predicted_held_clock_interval':report_interval(expected),
            'observed_held_clock_interval':report_interval(observed),
            'heldout_intersects':accepted,
            'positive_mass_shell_admits_all_three':accepted,
        }
    return {'board':'l202','footprint':FIXTURE,'circuit_ports':18,'construction':
            'Commissioned single-stock, coherent ring exchange; heavy Dirac spinor is a separately assigned positive control.',
            'units':'Energy differences are inverse exchange exposures, momentum is the registered translation mode times an unknown positive scale.',
            'confidence':'At least 99% simultaneous coverage under the registered independent Bernoulli sampling model. Retrospective comparison budgets all 9,504 quadratures in the 1,584-entry register; it replays only six entries.',
            'results':output}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--collider',type=Path,required=True, help="Original archived collider source or data directory for this comparison")
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    result=audit(args.collider)
    raw=json.dumps(result,indent=2)+'\n'
    if args.verify and (HERE/'results.json').read_text()!=raw:
        raise SystemExit('Saved result differs from the reproducible replay')
    print(raw,end='')
