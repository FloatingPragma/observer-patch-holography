"""Clock the actual forming-mouth launch and the detector-conditioned stock used for timed flight."""

import argparse
import hashlib
import json
import math
from pathlib import Path

from model.candidate_laws.reciprocal_seam_history.inputs import science_module, tile_bytes
import sys

import numpy as np
from scipy.linalg import eigh
import sympy as sp

from ..blind_spectroscopy.family_access import RELEASE_SHA

HERE = Path(__file__).resolve().parent

TAG = 4293383343
PHASES = (("zero", 0.), ("quarter_turn", math.pi/2), ("half_turn", math.pi))
SHOTS = 2**28
DT = .18
# Three preparations, three radius-three groups with four sine delays
# each, plus four selected-line quadratures per preparation. Reserve
# another 0.5% for the independently timed flight experiment.
READS = 48
TOL = math.sqrt(2*math.log(2*READS/.005)/SHOTS)


def bounds(lo, hi):
    return [math.floor((lo-1e-11)*1e7)/1e7, math.ceil((hi+1e-11)*1e7)/1e7]


def chart(case, edges, radius):
    graph = science_module("birth_exchange_audit").graph
    size, links = graph(case, edges, radius)
    lap = np.zeros((size,size), dtype=np.int64)
    for i,j in links:
        lap[i,i] += 1
        lap[j,j] += 1
        lap[i,j] -= 1
        lap[j,i] -= 1
    energies, modes = eigh(lap*.5)
    # The disjoint cell interiors have largest adjacency-Laplacian gap
    # (5+sqrt(5))/2. External contacts form a matching of norm at most 1.
    external = [site for pair in links if pair[0]//12 != pair[1]//12 for site in pair]
    if len(external) != len(set(external)) or energies[0] < -1e-12:
        raise ValueError("Invalid open material exchange")
    highest = (7+math.sqrt(5))/2
    if energies[-1] > highest + 1e-12:
        raise ValueError("Cell/matching bound does not hold")
    return lap, energies, modes, highest


def pointer(label, value, acceptance):
    # Independently sample fresh replicas until the registered preparation
    # is accepted; the final binary Ramsey result is conditional on that.
    seed = int.from_bytes(hashlib.sha256(label.encode()).digest()[:8], "big")
    rand = np.random.default_rng(seed)
    extra = int(rand.negative_binomial(SHOTS, acceptance)) if acceptance < 1 else 0
    hits = int(rand.binomial(SHOTS, (1+value)/2))
    return {"accepted": SHOTS, "launched": SHOTS+extra, "plus": hits}, 2*hits/SHOTS-1


def mean_clock(label, packet, energy, basis, ceiling, acceptance):
    weights = abs(basis.T@packet)**2
    ideal = float(weights@energy)
    registers, reads = [], []
    for multiple in (1,2,3,4):
        dwell = DT*multiple
        value = weights@np.sin(dwell*energy)
        reg, read = pointer(f"{label}/sine/{multiple}", value, acceptance)
        registers.append({"dwell": round(dwell,3), **reg})
        reads.append(read)
    # g(x)=(672sin x-168sin 2x+32sin 3x-3sin 4x)/420 has
    # 1-g'(x)=(8/35)(1-cos x)^4. Thus 0<=x-g(x)<=x^9/630 on x>=0.
    # This bounds the generator's mean even for a broad superposition.
    estimate = np.dot([672,-168,32,-3],reads)/(420*DT)
    statistical = 875*TOL/(420*DT)
    truncation = ceiling**9*DT**8/630
    interval = bounds(estimate-statistical, estimate+statistical+truncation)
    if not interval[0] <= ideal <= interval[1]:
        raise ValueError("Source-clock mean missed the finite calculation")
    variance = weights@((energy-ideal)**2)
    return {"acceptance_probability":round(float(acceptance),12), "clock_registers": registers,
            "estimated_mean_exchange_energy_interval":interval, "ideal_mean": round(ideal,10),
            "ideal_variance":round(float(variance),10)}


def source(case, phase, size):
    a = case["source"]["gateway"]
    b = 12*case["partner_cell"]+case["partner"]["gateway"]
    packet = np.zeros(size, dtype=complex)
    packet[[a,b]] = [1, -np.exp(1j*phase)]
    return packet/math.sqrt(2)


def select_cell(packet, indices):
    result = np.zeros_like(packet)
    result[indices] = packet[indices]
    prob = float(np.vdot(result,result).real)
    return result/math.sqrt(prob), prob


def line_clock(label, packet, energy, basis, line_id, receiver):
    space = basis[:, abs(energy-line_id)<1e-8]
    if space.shape[1] != 2:
        raise ValueError("Archived sharp-line multiplicity differs")
    projected = space@(space.T@packet)
    acceptance = float(np.vdot(projected,projected).real)
    projected /= math.sqrt(acceptance)
    stationary = np.abs(projected)**2
    line_energy = float(energy[np.argmin(abs(energy-line_id))])
    if np.max(abs((basis*energy)@(basis.T@projected)-line_energy*projected)) > 1e-11:
        raise ValueError("Projected stock is outside the line")
    registers = []
    intervals = []
    for t in (.4,.6):
        phase = np.vdot(projected,basis@(np.exp(1j*t*energy)*(basis.T@projected)))
        cosreg, c = pointer(f"{label}/line/{t}/cos", phase.real, acceptance)
        sinreg, s = pointer(f"{label}/line/{t}/sin", phase.imag, acceptance)
        registers.append({"dwell":t, "cosine":cosreg,"sine":sinreg})
        angle = math.atan2(s,c)
        d = math.asin(math.sqrt(2)*TOL/math.hypot(s,c))
        # One entire available impulse band fits in [0,pi) at these delays.
        if not 0 < angle-d < angle+d < math.pi:
            raise ValueError("Clock phase branch is ambiguous")
        intervals.append(((angle-d)/t, (angle+d)/t))
    line_bounds = bounds(max(lo for lo,_ in intervals),min(hi for _,hi in intervals))
    if not line_bounds[0] <= line_energy <= line_bounds[1]:
        raise ValueError("Selected line clocks disagree")
    # Position after a precise start click is a new preparation.
    _, p = select_cell(projected, slice(12*receiver,12*(receiver+1)))
    return {"line_acceptance":round(acceptance,12),"clock_registers":registers,
            "selected_line_energy_interval":line_bounds,
            "stationary_cell_probabilities":[round(float(v),12) for v in stationary.reshape(-1,12).sum(axis=1)],
            "third_cell_probability_at_every_delay": round(p,12)}


def mod_rank(matrix, prime):
    m = matrix.copy()%prime
    rank = 0
    for col in range(m.shape[1]):
        pivots = np.flatnonzero(m[rank:,col])
        if not len(pivots):
            continue
        pivot = rank + int(pivots[0])
        m[[rank,pivot]] = m[[pivot,rank]]
        inverse = pow(int(m[rank,col]), -1, prime)
        if rank+1 < len(m):
            factors = (m[rank+1:,col]*inverse)%prime
            m[rank+1:] = (m[rank+1:] - factors[:,None]*m[rank])%prime
        rank += 1
    return rank


def line_compare(lap, polynomial):
    # If f(L) is invertible modulo any prime it is nonsingular over Q.
    # None of the roots of f can then be an eigenvalue of this larger cut.
    x = sp.Symbol("x")
    coeff = [int(v) for v in sp.Poly(sp.sympify(polynomial),x).all_coeffs()]
    for prime in (1009,1013,1019):
        value = np.zeros_like(lap)
        for c in coeff:
            value = (value@lap+c*np.eye(len(lap),dtype=np.int64))%prime
        rank = mod_rank(value,prime)
        if rank == len(lap):
            return {"factor_of_twice_line_energy":polynomial,"rank_mod_prime":rank,"prime":prime}
    raise ValueError("Modular tests cannot exclude the spectral factor")


def run(tile):
    raw = tile_bytes(tile)
    if hashlib.sha256(raw).hexdigest() != RELEASE_SHA:
        raise ValueError("Changed chart")
    release = json.loads(raw)
    case = next(c for c in release["cases"] if c["id"] == TAG)
    third = next(i for i,c in enumerate(case["cells"]) if c["offset"]==case["formation"]["receiver_offset"])
    edge, = [(a,p,b,q) for a,p,b,q in case["gateways"] if a==0 and b==third]
    port = 12*third+edge[3]
    archived_path = HERE.parent/"blind_spectroscopy/tagged-lines.json"
    archived = json.loads(archived_path.read_text())
    opened = next(c for c in archived["cases"] if c["footprint"]==TAG)["gates"]["open"]
    line_id = opened["strongest_positive_joint_excess_line"]
    line = next(r for r in opened["lines"] if r["exchange_energy"] == line_id)
    _, small_e, small_v, _ = chart(case,release["internal"],1)
    lap, energy, modes, ceiling = chart(case,release["internal"],3)
    arms, sharp = {}, {}
    for name, k in PHASES:
        small = source(case,k,len(small_e))
        sharp[name] = line_clock(name,small,small_e,small_v,line_id,third)
        birth = source(case,k,len(lap))
        evolved = modes@(np.exp(-4j*energy)*(modes.T@birth))
        cell, p_cell = select_cell(evolved,slice(12*third,12*(third+1)))
        point, p_point = select_cell(evolved,port)
        arms[name] = {key:mean_clock(f"{name}/{key}",state,energy,modes,ceiling,p) for key,state,p in
                      (("before_start_detector",birth,1),("after_whole_cell_yes",cell,p_cell),("after_precise_port_yes",point,p_point))}
    return {"scope":"Conditional on the specified commissioned one-stock exchange, H=L/2 in inverse exposures, at the original forming mouths. Fresh independently heralded preparations for each energy-clock setting.",
            "tag":TAG, "station_addresses":case["formation"], "input_sha256":RELEASE_SHA,
            "open_four_cell_line":line_id,"previous_line_receipt_sha256":hashlib.sha256(archived_path.read_bytes()).hexdigest(),
            "line_clock_on_original_star":sharp, "selected_stationarity":"H P_E = E P_E; every accepted vector acquires a common phase during undisturbed free evolution. Its complete position law is constant at all times. A subsequent local start click generally mixes energies.",
            "radius_three_line_exclusion":{**line_compare(lap,line["factor_of_twice_energy"]),
                                          "nearest_larger_chart_exchange_energy":round(float(energy[np.argmin(abs(energy-line_id))]),10)},
            "clock_method":"Idle versus free controlled evolution Ramsey sine quadratures with four delays measure a uniformly bounded approximation to the energy mean, including broad preparations. Both quadratures at two delays read the line-selected return phase without winding ambiguity.",
            "simultaneous_coverage":"99.5% Hoeffding over 48 conditional Ramsey registers with independent Bernoulli sampling. Mean intervals include the one-sided finite-difference error. Register counts are generated from binomial totals; original-launch totals are simulated negative-binomial counts.",
            "radius_three_start_join":{"cells":len(lap)//12, "original_facing_ports":[case["source"]["gateway"],case["partner"]["gateway"]],
                                       "release_phase_on_partner_radians":[0,round(math.pi/2,12),round(math.pi,12)],
                                       "flight_before_start_exposures":4, "start_observer":case["formation"]["receiver_offset"],
                                       "precise_start_port":edge[3], "operator_norm_ceiling":round(ceiling,12), "arms":arms},
            "physical_rest_energy":None}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tile",type=Path, default=None, help="Optional original compact-cell table; defaults to registered RER wiring")
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    output = json.dumps(run(args.tile),indent=2)+"\n"
    path = HERE/"energy.json"
    if args.verify:
        if path.read_text()!=output:
            raise SystemExit("Energy-clock receipts differ")
        print("Verified four-cell stationary line, larger chart exclusion and matched three-setting clock acquisition.")
    else:
        path.write_text(output)
