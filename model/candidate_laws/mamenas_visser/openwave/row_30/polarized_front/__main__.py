"""Acquire native polarization notices and calibrated matter-phase controls."""
from hashlib import sha256
from pathlib import Path
import math

import numpy as np
from scipy.stats import beta

from model.executable_model.carrier import cell, federation
from ...clock_readout import run_cli
from .front import (BLANK, SECOND, START, active, exhaustive_cell, first_active, front,
                    history, launch, loss, negative, one_edge_controls, pure)


HERE = Path(__file__).resolve().parent
N = 2**32
SEEDS = (3092621, 3092629)
MULTIPLICITY = 128


def interval(k):
    """Bonferroni simultaneous 99% original-start binomial coverage."""
    a = .01/(2*MULTIPLICITY)
    lo = float(beta.ppf(a,k,N-k+1)) if k else 0.
    hi = float(beta.isf(a,k+1,N-k)) if k<N else 1.
    return [lo,hi]


def boards(ray, emission):
    summaries, cell_law = [], []
    max_error = 0.
    for board in (cell(),*(federation(i) for i in range(3))):
        shells, logs, paths = front(board, ray)
        samples = []
        for d, shell in enumerate(shells[1:],1):
            y = shell[0]
            vals = [float((logs[k]+math.log(emission))/math.log(10)) for k in shell if np.isfinite(logs[k])]
            samples.append({"distance":d,"ports":len(shell),"recipient":y,"shortest_routes_to_recipient":paths[y],
                            "finite_positive_receivers":len(vals),
                            "min_max_log10_per_original":[min(vals),max(vals)] if vals else None,
                            "recipient_log10_per_original":float((logs[y]+math.log(emission))/math.log(10))
                            if np.isfinite(logs[y]) else None})
            if board.cells == 1:
                literal = exhaustive_cell(board,ray,d)
                for later in shells[d+1:]:
                    if max(abs(literal[later]))>1e-13:
                        raise ArithmeticError("Signal ahead of first native contact")
                err = np.max(abs(literal[shell]-np.exp(logs[shell])))
                max_error = max(max_error, float(err))
                cell_law.append(float(np.exp(logs[y])))
        summaries.append({"cells":board.cells,"ordered_seams":2*len(board.seams),"shells":samples})
    if max_error > 2e-12:
        raise ArithmeticError("Earliest response disagrees with full sign-word execution")
    return summaries, cell_law, max_error


def conjugate_tapes(board):
    rng = np.random.default_rng(3092653)
    largest = dict(probability=0., remote_material=0., conjugate_material=0.)
    total_active = 0
    for _ in range(96):
        source = (BLANK+1j*SECOND)/math.sqrt(2)
        left = np.tile(BLANK,(board.n,1))
        right = left.copy()
        left[START], right[START] = source,source.conj()
        for _ in range(48):
            a,b = board.seams[int(rng.integers(len(board.seams)))]
            if rng.integers(2):
                a,b = b,a
            left_p,right_p = negative(left[a],left[b]),negative(right[a],right[b])
            largest['probability'] = max(largest['probability'],abs(left_p-right_p))
            if rng.random()<left_p:
                turn = active(a%12,b%12)
                for v in (left,right):
                    v[a],v[b] = turn @ v[a],turn @ v[b]
                total_active += 1
            largest['conjugate_material'] = max(largest['conjugate_material'],float(np.max(abs(left.conj()-right))))
            largest['remote_material'] = max(largest['remote_material'],float(np.max(abs(np.delete(left-right,START,axis=0)))))
    if max(largest.values())>1e-12 or total_active==0:
        raise ArithmeticError("Conjugate record identity or active control failed")
    return {"paired_tapes":96,"events_per_tape":48,"active_events":total_active,"largest_discrepancies":largest}


def helicity(rng, board):
    qplus = (BLANK+1j*SECOND)/math.sqrt(2)
    qminus = qplus.conj()
    effects = [pure(qplus),pure(qminus),np.eye(6)-pure(qplus)-pure(qminus)]
    y = min(board.neighbours[START])
    plates = {}
    for name,state in (("right",qplus),("left",qminus)):
        local = pure(state)
        native, exchange = one_edge_controls(board,y,state)
        for arm,rho in (("source",local),("ordinary",native),("exchange",exchange)):
            probs = np.maximum(0,[np.trace(rho@e).real for e in effects])
            probs /= sum(probs)
            counts = rng.multinomial(N,probs)
            bands = [interval(int(count)) for count in counts]
            if any(not lo-1e-13<=p<=hi+1e-13 for p,(lo,hi) in zip(probs,bands)):
                raise ArithmeticError("Handedness bins outside simultaneous calibration")
            plates[name+"_"+arm] = {"expectation":float(probs[0]-probs[1]),
                                    "probabilities":probs.tolist(),"original_counts":counts.tolist(),
                                    "signed_interval_99":[bands[0][0]-bands[1][1],bands[0][1]-bands[1][0]]}
    return plates


def run():
    ray, signs, gap = launch()
    board = cell()
    summaries, probabilities, error = boards(ray,sum(signs))
    labs = []
    incident = len(board.neighbours[START])/len(board.seams)
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        panels = []
        for d, changed in enumerate(probabilities,1):
            masses = [1-sum(signs)]
            for weight in signs:
                masses.extend((weight*changed,weight*(1-changed)))
            counts = rng.multinomial(N,masses)
            hits = int(counts[1]+counts[3])
            bounds = interval(hits)
            if not bounds[0] <= sum(signs)*changed <= bounds[1]:
                raise ArithmeticError("Distance-front bins outside their simultaneous bounds")
            panels.append({"distance":d, "probability_per_emission":changed,"probability_per_original":sum(signs)*changed,
                           "counts":counts.tolist(),"remote_hits":hits,"original_interval_99":bounds})
        activity = []
        for copies in (1,16):
            for angle in (1/16,1/64,1/256):
                p = first_active(16,incident,math.sin(angle)**2,copies)
                k = int(rng.binomial(N,p))
                bounds = interval(k)
                if not bounds[0]<=p<=bounds[1]:
                    raise ArithmeticError("First active booking outside calibrated bounds")
                activity.append({"tilt":angle,"stops":16,"witnesses":copies,"active_at_least_once":k,
                                 "quiet":N-k,"prediction":p,"original_interval_99":bounds})
        labs.append({"seed":seed,"front":panels,"first_active":activity,"helicity":helicity(rng,board),
                     "native_histories":[history(board,ray,signs,rng,16) for _ in range(16)]})
    files = [HERE/"DESIGN.md", HERE/"front.py", Path(__file__), HERE.parents[2]/"candidate.py",
             HERE.parents[1]/"row_09/physical_decay/source.py",
             HERE.parents[1]/"row_09/native_energy_transfer/__main__.py",
             HERE.parents[5]/"model/experiments/mamenas_visser_formation/reference.py",
             HERE.parents[5]/"model/executable_model/carrier.py"]
    return {"schema":"oph.mv.polarized_front.v1","inputs_sha256":{
                str(p.relative_to(HERE.parents[5])):sha256(p.read_bytes()).hexdigest() for p in files},
            "launch":{"port":START,"donor_sign_weights":signs,"source_gap":gap,"source_blank_contrast":loss(ray)},
            "shots_per_simulated_bank":N,"front_counts_order":["no emission","+ emit and click","+ emit and quiet",
                "- emit and click","- emit and quiet"],"coverage":{"simultaneous":.99,"bin_budget":MULTIPLICITY},
            "boards":summaries,"cell_full_word_max_error":error,"conjugate_control":conjugate_tapes(board),"labs":labs}


if __name__=="__main__":
    run_cli(Path(__file__),run)
