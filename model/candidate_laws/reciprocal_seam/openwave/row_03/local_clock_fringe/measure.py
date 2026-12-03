"""Measure the same Level 202 tag against two local material hands."""

import argparse
import json
from itertools import product
from math import asin, atan2, log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA
from ...row_01.regional_moments import calibrated_turns
from ...row_02.reservoir_phase import EYE, decode, path_embedding, read_law, reference_word, source


OUT = Path(__file__).with_name("results.json")
SEED, SHOTS = 2026120320, 1 << 24
GAP, GAIN = (5-sqrt(5))/2, 1/(4*sqrt(3))
WAITS = ((.22,.22),(.42,.22),(.22,.42),(.51,.38),(.35,.52))
MODES = ("even", "odd")
ARMS = ("ordinary_quiet", "even", "odd", "which_route_copied")


def rail_unitary(t, mode, offset=0):
    swap = np.array([[0.,1.],[1.,0.]])
    H = (KAPPA+offset)*EYE + (EYE-swap)/2
    ray = np.array([1,1 if mode=="even" else -1])/sqrt(2)
    other = np.array([ray[0],-ray[1]])
    u = expm(-1j*t*H)
    phase = np.vdot(ray,u@ray)
    assert abs(np.vdot(other,u@ray)) < 1e-14 and abs(abs(phase)-1)<1e-14
    predicted = np.exp(-1j*t*(KAPPA+offset+(mode=="odd")))
    np.testing.assert_allclose(phase,predicted,rtol=0,atol=1e-14)
    return phase*EYE


def hand_probability(t, quadrature):
    return 1/6 + GAIN*(np.cos if quadrature==0 else np.sin)(GAP*t)


def number_to_exposure(counts):
    x,y = counts/SHOTS-1/6
    return atan2(y,x)/GAP


def clock_fringe(rng, tables, a, b):
    # On a start, each local hand produces one bit, both stocks leave the
    # original partner untouched to the read, and the seam reads reunion or
    # failure. The hand setting shares an acquisition ID with those readings.
    panels = np.empty((3,2,3,2,2,2),dtype=np.int64)
    for axis,quad in product(range(3),range(2)):
        p_a,p_b = hand_probability(a,quad),hand_probability(b,quad)
        joint = np.einsum("ab,c,d->abcd",tables[axis,quad],[1-p_a,p_a],[1-p_b,p_b])
        panels[axis,quad] = rng.multinomial(SHOTS,joint.ravel()).reshape(3,2,2,2)
    # Use one prechosen partner basis for each independent hand fit.
    hand_a = panels[2,:,:,:,1,:].sum(axis=(1,2,3))
    hand_b = panels[2,:,:,:,:,1].sum(axis=(1,2,3))
    t_a,t_b = number_to_exposure(hand_a),number_to_exposure(hand_b)
    measured = panels.sum(axis=(-1,-2))/SHOTS
    response = decode(measured)
    s = response.trace()/2
    return panels,t_a,t_b,s


def work_control():
    # Each battery rung has independently declared unit energy. Read it
    # at the end of a resonant reversible parity exchange at fixed load.
    # The absolute sector offset drops out of this comparison.
    basis = list(product(range(2),range(4)))
    gate = np.eye(len(basis),dtype=int)
    for initial in range(1,4):
        i,j = basis.index((0,initial)),basis.index((1,initial-1))
        gate[[i,j]] = gate[[j,i]]
    assert np.array_equal(gate @ gate,np.eye(len(basis)))
    result = {}
    for offset in (0,11,-5):
        energies = np.diag([KAPPA+offset+parity+rung for parity,rung in basis])
        assert np.array_equal(gate@energies,energies@gate)
        result[str(offset)] = {
            name:list(basis[np.argmax(gate[:,basis.index((mode,2))])])
            for mode,name in enumerate(MODES)
        }
        assert result[str(offset)]=={"even":[1,1],"odd":[0,3]}
    return {"initial_rung":2,"outcome_mode_and_rung_by_tried_common_offset":result,
            "gap_in_declared_storage_rungs":1}


def tag_control(rng, u, v):
    # Successful reunion acts as the same blank-return matrix on each
    # member of the tagged weak code. Compare both original observers' signs.
    psi = np.array([0,1,-1,0])/sqrt(2)
    pair = np.outer(psi,psi)
    operator = np.kron((u+v)/2,EYE)
    spent = []
    for label,initial in (("original_pair",pair),("independent_replacement",np.eye(4)/4)):
        restored = operator@initial@operator.conj().T
        norms = np.trace(restored).real
        assert abs(norms-.5*(1+(u.conj().T@v)[0,0].real))<1e-13
        fidelity = np.trace(pair@restored).real/norms
        assert abs(fidelity-(1 if label=="original_pair" else .25))<1e-13
        signs = []
        for axis in (np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])):
            probs = [np.trace(np.kron((EYE+a*axis)/2,(EYE+b*axis)/2)@restored).real
                     for a,b in product((-1,1),repeat=2)]
            probs = np.array([*probs,1-norms]).clip(0,1)
            signs.append(rng.multinomial(SHOTS,probs/probs.sum()).tolist())
        spent.append({"preparation":label,"exact_original_pair_fidelity_given_reunion":fidelity,
                      "joint_local_signs_mm_mp_pm_pp_and_failed_reunion_X_Y_Z":signs})
    return spent


def run():
    addresses,heralds = source()
    assert addresses==(1597149965,1597149962,1597149967)
    W = path_embedding()
    plate,word = reference_word(calibrated_turns()[0][::2])
    assert (0,1) in set(map(tuple,CELL_SEAMS))
    rng = np.random.default_rng(SEED)
    # Four estimates for each joint panel. Hand click is Bernoulli, the
    # signed fringe is in [-1,1]; convert its two component errors to angle.
    eps = sqrt(log(2*len(ARMS)*len(WAITS)*4/.01)/(2*SHOTS))
    time_radius = asin(sqrt(2)*eps/GAIN)/GAP
    phase_radius = asin(2*sqrt(2)*eps)
    results = {}
    for arm in ARMS:
        rows = []
        for a,b in WAITS:
            cp = arm=="which_route_copied"
            mode = "even" if cp else arm
            u,v = ((EYE,EYE) if mode=="ordinary_quiet" else (rail_unitary(a,mode),rail_unitary(b,mode)))
            law = read_law(W,heralds,u,v,plate,"coin_copy" if cp else "coherent")
            exact = decode(law)
            expected = u.conj().T@v if not cp else np.zeros_like(EYE)
            np.testing.assert_allclose(exact,expected,atol=1e-13,rtol=0)
            counts,t_a,t_b,z = clock_fringe(rng,law,a,b)
            assert abs(t_a-a)<time_radius and abs(t_b-b)<time_radius
            assert abs(z-(np.trace(expected)/2)) < 2*sqrt(2)*eps
            entry = {"commissioned_local_exposures":[a,b],
                     "exposures_inferred_from_two_local_hands":[t_a,t_b],
                     "fringe_cosine_and_sine":[z.real,z.imag],
                     "exact_fringe":[float(expected[0,0].real),float(expected[0,0].imag)],
                     "joint_counts_partner_axis_quadrature_partner_sign_reunion_handA_handB":counts.tolist()}
            dt = t_a-t_b
            if not cp and abs(a-b)>1e-12:
                sign = 1 if dt>0 else -1
                assert sign==np.sign(a-b)
                phase = sign*atan2(z.imag,z.real)
                d = abs(dt)
                assert d>2*time_radius
                rate = [float(lo) for lo in ((phase-phase_radius)/(d+2*time_radius),
                                             (phase+phase_radius)/(d-2*time_radius))]
                if arm=="ordinary_quiet":
                    rate = [(phase-phase_radius)/(d-2*time_radius),(phase+phase_radius)/(d-2*time_radius)]
                    assert rate[0]<0<rate[1]
                else:
                    assert rate[0]<KAPPA+(mode=="odd")<rate[1]
                entry["simultaneous_99pct_rate_interval_rad_per_booked_exposure"]=rate
            rows.append(entry)
        results[arm] = rows
    # Turning off a uniform *relative* exposure would be a different control.
    # This one multiplies both branches by the same phase throughout a common
    # closed-lab interval. Compare all reference/herald probabilities.
    u,v = (rail_unitary(x,"even") for x in WAITS[1])
    common = np.exp(-1j*11*.83)
    np.testing.assert_allclose(read_law(W,heralds,common*u,common*v,plate),
                               read_law(W,heralds,u,v,plate),rtol=0,atol=1e-13)
    even,odd = (results[name][1]["simultaneous_99pct_rate_interval_rad_per_booked_exposure"] for name in MODES)
    assert even[1]<odd[0]
    return {"law":"Reciprocal Seam","authenticated_source_vacancy_partner":addresses,
            "phase_reference_native_port_word":word,"hand_rate_rad_per_booked_exposure":GAP,
            "shots_per_setting":SHOTS,"seed":SEED,
            "simultaneous_99pct_exposure_halfwidth":time_radius,
            "simultaneous_99pct_fringe_phase_halfwidth":phase_radius,
            "relative_phase_sign_convention":"arg(U_home^dagger U_peer) = energy*(t_home-t_peer)",
            "clock_source":"Independent two-mode hands on both replicas of the local controller. Their click laws "
                           "are sampled alongside the terminal measurements and preserve route coherence.",
            "limits":"Commissioned coherent waiting and reunion. The independent readings measure booked exposure. "
                     "Proper-time geometry, a physical vacuum-referenced rest energy, and a native dwell are open.",
            "arms":results,"work_gap_control":work_control(),"original_tag_reunion_control":tag_control(rng,u,v)}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write",action="store_true")
    mode.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    text=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.write:
        OUT.write_text(text)
    else:
        assert OUT.read_text()==text,"Stored local-clock comparison differs"
    print("Same-tag local-clock fringe and energy comparison checked")
