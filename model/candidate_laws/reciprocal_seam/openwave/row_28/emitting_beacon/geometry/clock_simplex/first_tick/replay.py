"""Compare a running hand with an independently fixed first-tick foil."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
import json
from math import asin, ceil, floor, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.experiments.joined_seam.running_clock import material_rate
from ..two_tick import carried
from ..two_tick.custody import ARCHIVE, TRACK, require


HERE = Path(__file__).resolve().parent
SHOTS = 2**20
CALIBRATION_LAYERS = 50
EXPECTED_LAYERS = (16, 15, 17, 15)
I = np.eye(2)
Y = np.array([[0, -1j], [1j, 0]])
X = np.array([[0, 1], [1, 0]])
Z = np.diag([1., -1.])
START = np.array([1., 0.], complex)
COEFF = float(material_rate())


def reference():
    # A supplied inertial bench, not a fit to either Level 1 chart.
    # The local calibration says 50 equal program slots in one chart-time
    # tick. Three wire polarities are fixed before collecting any phases.
    duration = Fraction(sum(EXPECTED_LAYERS), CALIBRATION_LAYERS)
    v = Fraction(4, 5)
    arms = {}
    for arm, speed, u0, v0 in (
        ("rest", 0, 11, 19),
        ("outward", v, 31, 43),
        ("inward", -v, 61, 73),
    ):
        u1, v1 = u0 + duration*(1-speed), v0 + duration*(1+speed)
        du, dv = u1-u0, v1-v0
        proper = duration if not speed else Fraction(3, 5)*duration
        require(du*dv == proper**2 and (du+dv)/2 == duration, "Invalid independent radar foil")
        require(proper > Fraction(9, 8) if arm == "rest" else proper < Fraction(7, 8),
                "Reference does not resolve one tick under the guard")
        arms[arm] = {
            "start_null_marks": list(map(str, (u0, v0))),
            "stop_null_marks": list(map(str, (u1, v1))),
            "proper_ticks": str(proper),
            "first_proper_tick_at_stop": proper > 1,
            "segment_multiplier": str(proper/duration),
        }
    return {"domain": "supplied affine bench, not a native radar measurement",
            "chart_time_in_reference_ticks": str(duration),
            "named_level1_events_for_the_carrier_transfer_only": TRACK,
            "defensible_elapsed_time_margin": "1/8", "arms": arms}


def crossed_hand(archive):
    links, manifest, journal, book = carried.native_rows(archive)
    labels = carried.exact_swap_control(links)
    by_leg = [carried.stage(a, b, links[a, b], False) for a,b in pairwise(carried.OWNERS)]
    require(tuple(map(len, by_leg)) == EXPECTED_LAYERS, "Changed exposure schedule")
    home = [carried.port(carried.OWNERS[0], p) for p in carried.TRIANGLES[0]]
    arrival = [carried.port(carried.OWNERS[-1], p) for p in carried.TRIANGLES[0]]
    stock = np.zeros(carried.SIZE, complex)
    stock[home] = np.array([1, 1j, 1])/sqrt(3)
    shape = stock[home].copy()
    hand = START.copy()
    history = [hand.copy()]

    # A separate check combines transport and the hand generator on
    # the exact one-stock block for each scheduled live port pair.
    gate = expm(-1j*pi*COEFF*Y)
    exchange = 8*I+(I-X)/2
    for p in (pi/2, pi):
        joint = np.kron(exchange,I)+np.kron(I,COEFF*Y)
        split = np.kron(expm(-1j*p*exchange),expm(-1j*p*COEFF*Y))
        np.testing.assert_allclose(expm(-1j*p*joint),split,rtol=0,atol=3e-14)

    for leg, owner in zip(by_leg, carried.OWNERS[1:], strict=True):
        for bonds,duration in leg:
            require(duration == pi,"Unexpected gate duration")
            stock = carried.evolve(stock,bonds,duration)
            hand = gate @ hand
            history.append(hand.copy())
        stores = [carried.port(owner,p) for p in carried.TRIANGLES[0]]
        np.testing.assert_allclose(stock[stores],shape,rtol=0,atol=2e-12)
    np.testing.assert_allclose(stock[arrival],shape,rtol=0,atol=2e-12)
    for i,h in enumerate(history):
        np.testing.assert_allclose(h,expm(-1j*i*pi*COEFF*Y)@START,rtol=0,atol=2e-13)

    return history,{"manifest_sha256": manifest,"journal_sha256": journal,
                    "custody_receipt_sha256": book,
                    "native_mouth_pairs_along_frozen_route": [[a,b,*links[a,b]] for a,b in links],
                    "arrival_labels_on_each_leg": labels,
                    "booked_exposure_in_pi_units_by_leg": list(EXPECTED_LAYERS)}


def reference_hand(n, elapsed_ratio):
    gate = expm(-1j*pi*float(elapsed_ratio)*COEFF*Y)
    hand = START.copy()
    states = [hand.copy()]
    for _ in range(n):
        hand = gate@hand
        states.append(hand.copy())
    return states


def decoded_bank(name, hist, phase_guard):
    seed = int.from_bytes(sha256(("RS/Level1/first-tick/"+name).encode()).digest()[:16], "big")
    rng = np.random.default_rng(seed)
    coords = np.array([[np.vdot(h, a@h).real for a in (Z,X)] for h in hist])
    counts = rng.binomial(SHOTS, np.clip((1+coords)/2,0,1))
    obs = 2*counts/SHOTS-1
    angles = np.unwrap(np.arctan2(obs[:,1],obs[:,0]))
    require(np.min(np.diff(angles)) > 2*phase_guard
            and np.max(np.diff(angles)) < pi-2*phase_guard,
            "Insufficient certified branch separation at a checkpoint")
    # The declared factors are either the full rate or 3/5 of that rate.
    # The branch is fixed by the supplied unitary, not by the endpoint bit.
    model_steps = np.diff(np.unwrap(np.arctan2(coords[:,1], coords[:,0])))
    require(np.all(np.isclose(model_steps,2*pi*COEFF,atol=2e-13,rtol=0)
                   | np.isclose(model_steps,6*pi*COEFF/5,atol=2e-13,rtol=0))
            and 2*pi*COEFF < pi-2*phase_guard,"Unresolved generator phase branch")
    centre = float(angles[-1]-angles[0])
    return {"counts_ZX_by_checkpoint": counts.tolist(),
            "total_unwrapped_phase_rad_bounds": [centre-2*phase_guard,centre+2*phase_guard]}


def result(archive):
    moving, provenance = crossed_hand(archive)
    foil = reference()
    n = len(moving)-1
    # The reference controls are passed to the comparator as independently
    # labelled timing traces, not used to alter any moving-law gate.
    histories = {
        "one_station_tick_calibration": reference_hand(CALIBRATION_LAYERS,1),
        "stationary_running_hand_equal_program": reference_hand(n,1),
        "carried_running_hand_on_level1_route": moving,
        "ideal_affine_rest_reader_positive_control": reference_hand(n,1),
        "ideal_affine_outward_reader_positive_control": reference_hand(n,Fraction(3,5)),
        "ideal_affine_inward_reader_positive_control": reference_hand(n,Fraction(3,5)),
    }
    banks = 2*sum(map(len,histories.values()))
    epsilon = sqrt(log(2*banks/.01)/(2*SHOTS))
    phase_guard = asin(2*sqrt(2)*epsilon)
    measured = {k:decoded_bank(k,hist,phase_guard) for k,hist in histories.items()}
    scale = measured.pop("one_station_tick_calibration")
    low, high = scale["total_unwrapped_phase_rad_bounds"]
    for key, arm in measured.items():
        a,b = arm["total_unwrapped_phase_rad_bounds"]
        interval = [floor(a/high*10**12)/10**12,ceil(b/low*10**12)/10**12]
        arm["elapsed_tick_interval"] = interval
        require(interval[1] < 1 or interval[0] > 1, "Readout cannot resolve first tick")
        bit = interval[0] > 1
        arm["first_tick_at_stop"] = bit
        require(bit == ("outward_reader" not in key and "inward_reader" not in key),
                "Phase readout and control fixture disagree")
    a, b = measured["stationary_running_hand_equal_program"], measured["carried_running_hand_on_level1_route"]
    require(max(a["elapsed_tick_interval"][0],b["elapsed_tick_interval"][0]) <=
            min(a["elapsed_tick_interval"][1],b["elapsed_tick_interval"][1]), "Equal-exposure mismatch")
    require(foil["arms"]["outward"]["first_proper_tick_at_stop"] is False
            and b["first_tick_at_stop"] is True,"Did not separate proper from booked tick")
    return {"scope":"Booked one-stock trajectory on mounted Level 1 gates plus an independent flat timing foil. "
                   "The foil is not geometry observed on that trajectory and there is no qualified native proper-arrival bit.",
            **provenance,
            "running_hand_model":"Commissioned commuting stock/hand generator. Same clock factor as joined-seam running lift.",
            "control_reference":foil,"shots_per_checkpoint_quadrature":SHOTS,
            "simultaneous_probability_of_coverage":.99,"quadrature_bank_count":banks,
            "station_tick_calibration":scale,"readouts":measured}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=ARCHIVE)
    p.add_argument("--verify",action="store_true")
    args = p.parse_args()
    output = json.dumps(result(args.archive),indent=2)+"\n"
    saved = HERE/"first-tick.json"
    if args.verify:
        require(saved.read_text()==output,"First-tick receipt changed")
        print("Verified the running carrier and the independently timed first-tick control")
    else:
        print(output,end="")


if __name__ == "__main__":
    main()
