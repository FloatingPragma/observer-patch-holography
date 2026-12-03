"""Time a pattern at two registered observing stations and independently clock its energy."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
TAG = 4293383343
N = 24
SHOTS = 2**21
ALPHA = .01/400  # Covers all acquired individual pointer bounds, including adaptive clock banks.
SOURCE, PARTNER = 3, 4
DETECTORS = (11, 15)


def record_bounds(hits):
    low = 0 if hits == 0 else beta.ppf(ALPHA/2, hits, SHOTS-hits+1)
    high = 1 if hits == SHOTS else beta.ppf(1-ALPHA/2, hits+1, SHOTS-hits)
    return low, high


def show(interval):
    return [math.floor((interval[0]-1e-12)*1e6)/1e6, math.ceil((interval[1]+1e-12)*1e6)/1e6]


def read_geometry(collider):
    data = collider / "docs/LSS/data"
    raw = (data/"colour-routes.json").read_bytes()
    if hashlib.sha256(raw).hexdigest() != "27e0be495d0a889398fd740d5c5cf228dbf723b18070ceda8d9701b7f765b0e4":
        raise ValueError("Unexpected closed-route release")
    route = next(r for r in json.loads(raw)["routes"] if r["fixture"] == TAG and r["length"] == N)
    sites = route["sites"]
    packet = json.loads((data/"compact-cells.json").read_text())
    case = next(c for c in packet["cases"] if c["id"] == TAG)
    if ([sites[i]["station"] for i in (SOURCE, PARTNER)] !=
            [case["formation"][k] for k in ("source_offset", "partner_offset")]):
        raise ValueError("Wrong native strict birth")
    if [sites[i]["port"] for i in (SOURCE, PARTNER)] != [0, 3]:
        raise ValueError("Wrong native forming mouths")
    if sites[DETECTORS[0]]["station"] == sites[DETECTORS[1]]["station"]:
        raise ValueError("Two distinct observers required")
    return route


def launch(first):
    # Condition the original weak singlet on an upper partner at the forming cut.
    # A single lower stock is now at the source. Prepare the desired packet
    # with adjacent real stock splitters and local phases, while propagation is held.
    positions = np.arange(N)
    modes = np.exp(2j*np.pi*np.outer(positions-SOURCE, [first, first+1])/N)/np.sqrt(N)
    target = modes.sum(axis=1)/np.sqrt(2)
    order = (SOURCE + positions) % N
    packet = np.zeros(N, dtype=complex)
    packet[SOURCE] = 1
    for a, b in zip(order[:-1], order[1:]):
        amplitude = packet[a].real
        required = abs(target[a])
        if required > amplitude + 1e-12:
            raise ValueError("Splitter requested more amplitude than available")
        packet[a], packet[b] = required, np.sqrt(max(0, amplitude**2-required**2))
    packet *= np.exp(1j*np.angle(target))
    if not np.allclose(packet, target, atol=2e-13):
        raise ValueError("Local launch sequence did not prepare the tagged packet")
    return modes, packet


def count(rng, p):
    return int(rng.binomial(SHOTS, np.clip(p, 0, 1)))


def crossings(evolve, rng, last_coarse_time=20):
    records = []
    bounds = []
    for station in DETECTORS:
        measurements = {}
        def read(t):
            amplitude = evolve(t)[station]
            probability = float(np.sum(abs(amplitude)**2))
            hits = count(rng, probability)
            lo, hi = record_bounds(hits)
            side = "below" if hi < 1/N else "above" if lo > 1/N else "unresolved"
            measurements[t] = (hits, side)
            return side
        below, above = None, None
        for t in range(last_coarse_time+1):
            side = read(t)
            if side == "below":
                below = t
            if side == "above":
                above = t
                break
        if below is None or above is None:
            raise ValueError("First upward crossing not bracketed")
        # Adjacent-mode occupation gives one sinusoid of angular frequency
        # below two per exposure. A fully missed crossing pair takes > pi/2
        # exposures above threshold; check that earlier records exclude one.
        certified_below = [t for t, (_, side) in measurements.items() if side == "below"]
        if certified_below[0] != 0 or any(b-a >= np.pi/2 for a,b in zip(certified_below,certified_below[1:])):
            raise ValueError("Cannot exclude a missed earlier crossing")
        if above-below >= np.pi:
            raise ValueError("Coarse bracket cannot isolate a single rising edge")
        for t in np.linspace(below, above, 17)[1:-1]:
            read(float(t))
        below = max(t for t, (_, side) in measurements.items() if side == "below")
        above = min(t for t, (_, side) in measurements.items() if side == "above")
        if below >= above:
            raise ValueError("Detector records give inconsistent upward crossing")
        records.append([{"time":t, "hits":v[0], "side":v[1]} for t,v in sorted(measurements.items())])
        bounds.append((below, above))
    delay = bounds[1][0]-bounds[0][1], bounds[1][1]-bounds[0][0]
    distance = DETECTORS[1]-DETECTORS[0]
    if delay[0] <= 0:
        raise ValueError("Flight delay unresolved")
    return records, bounds, (distance/delay[1], distance/delay[0])


def clock(packet, evolve, rng):
    # Independent clocked overlaps. Equal spectral weights imply a positive
    # contrast times exp(-i mean-energy t) at both registered short delays.
    estimates, registers = [], []
    for t in (.5, 1.25):
        z = np.vdot(packet, evolve(t))
        hits = [count(rng,(1+x)/2) for x in (z.real, z.imag)]
        x,y = (2*h/SHOTS-1 for h in hits)
        radius = math.sqrt(2*math.log(2/ALPHA)/SHOTS)
        angular = math.asin(math.sqrt(2)*radius/math.hypot(x,y))
        angle = -math.atan2(y,x)
        estimates.append(((angle-angular)/t,(angle+angular)/t))
        registers.append({"time":t,"real_imag_hits":hits})
    lo, hi = max(v[0] for v in estimates), min(v[1] for v in estimates)
    if lo >= hi:
        raise ValueError("Two clock settings disagree")
    return registers,(lo,hi)


def acquisition(first, reference, rng):
    basis, packet = launch(first)
    k = np.array([first, first+1])*2*np.pi/N
    if reference:
        # The existing massless Dirac comparator on its positive-k branch.
        # Its right-moving internal spinor is identical at both wave numbers.
        energies = .8*k
    else:
        h = np.eye(N)-(np.roll(np.eye(N),1,axis=0)+np.roll(np.eye(N),-1,axis=0))/2
        energies = np.array([np.vdot(u,h@u).real for u in basis.T])
        if not np.allclose(h@basis,basis*energies,atol=1e-13):
            raise ValueError("Incorrect release frequencies")
    def evolve(time):
        return basis @ np.exp(-1j*energies*time)/np.sqrt(2)
    ptr, times, speed = crossings(evolve, rng)
    registers, energy = clock(packet, evolve, rng)
    return {"modes":[first,first+1],"crossing_times_A_B":times,"speed_links_per_exposure":show(speed),
            "mean_exchange_clock_interval":show(energy),"position_banks_A_B":ptr,"clock_banks":registers}, speed, energy


def massive_timing_control(c, reference_banks):
    """Blind the clock/flight inversion to a separately prepared Dirac reference mass."""
    rng = np.random.default_rng(4293383344)
    assigned_mass, reference_signal_speed = 1.3, .8
    arms = []
    for first in (2,5,9):
        modes, _ = launch(first)
        k = np.array([first, first+1])*2*np.pi/N
        energies = np.hypot(assigned_mass, reference_signal_speed*k)
        spinors = np.column_stack((np.sqrt((energies+assigned_mass)/(2*energies)),
                                  np.sqrt((energies-assigned_mass)/(2*energies))))
        def evolve(t):
            return (modes*np.exp(-1j*energies*t)) @ spinors/np.sqrt(2)
        times, bounds, speed = crossings(evolve, rng, last_coarse_time=40)
        # This reference's full energy can exceed pi/1.25. These selected
        # modes are below it, so both Ramsey readouts have one signed phase.
        if max(energies)*1.25 >= math.pi:
            raise ValueError("Reference clock can wind")
        registers, energy = clock(evolve(0), evolve, rng)
        arms.append({"modes":[first,first+1], "position_banks_A_B":times, "crossing_times_A_B":bounds,
                     "clock_banks":registers, "speed":speed, "energy":energy})
    count_banks = reference_banks + sum(sum(map(len, a["position_banks_A_B"]))+4 for a in arms)
    if count_banks>400:
        raise ValueError("Reference validation exceeds its separate counting budget")
    estimate = fit_and_predict([a["speed"] for a in arms], [a["energy"] for a in arms], c)
    training, expected, observed, _ = estimate
    if not (training[0] <= assigned_mass <= training[1]
            and max(expected[0],observed[0]) <= min(expected[1],observed[1])):
        raise ValueError("Massive timing reference failed the reserved release")
    return {"scope":"Separate commissioned Dirac spinor; both local position probabilities include its two components. The mass and mode labels are hidden from the timing and clock inversion.",
            "validation_banks_including_common_signal_control":count_banks,
            "coverage":"Separate simultaneous 99% register family including the signal-speed control.",
            "assigned_mass_checked_after_fit":assigned_mass, "two_speed_fit":show(training),
            "reserved_predicted_energy_increment":show(expected), "reserved_observed_energy_increment":show(observed),
            "arms":arms}


def reflected_packets():
    # The signed sublattice map S obeys S H S = 2I - H exactly.
    # Work with the integer matrix 2H for the native 24-port cycle.
    identity=np.eye(N,dtype=np.int64)
    twice_h=2*identity-np.roll(identity,1,axis=0)-np.roll(identity,-1,axis=0)
    signs=np.diag(np.where((np.arange(N)-SOURCE)%2==0,1,-1))
    if not np.array_equal(signs@twice_h@signs,4*identity-twice_h):
        raise ValueError("Reflection is not a symmetry of the wired cycle")
    _, low=launch(1)
    _, high=launch(10)
    if not np.allclose(signs@low.conj(),high,atol=1e-13):
        raise ValueError("Paired launch preparations violate the reflection rule")
    # Independently check all joint yes/no paths for three local interrogations.
    vals, vecs=np.linalg.eigh(twice_h/2)
    branches=[(low, high)]
    for dt, port in [(.75,DETECTORS[0]),(2.5,DETECTORS[1]),(1.25,SOURCE)]:
        unitary=(vecs*np.exp(-1j*dt*vals))@vecs.T
        next_branches=[]
        for a,b in branches:
            for yes in (False,True):
                mask=(np.arange(N)==port)==yes
                left,right=(unitary@a)*mask,(unitary@b)*mask
                if abs(np.vdot(left,left).real-np.vdot(right,right).real)>1e-13:
                    raise ValueError("Independently propagated joint click probabilities differ")
                next_branches.append((left,right))
        branches=next_branches
    return {"preparations":[[1,2],[10,11]],"spectral_reflection_for_each_mode":"j -> 12-j (mod 24)",
            "exact_integer_generator_identity":"S (2H) S = 4I - 2H, S alternating on the two sublattices",
            "propagation_identity":"U(t) S conjugate(psi) = exp(-2 i t) S conjugate(U(t) psi)",
            "joint_positions":"Every real diagonal position projector commutes with S and conjugation. Inserting any sequence of such readouts preserves the reflected relation between unnormalised outcome branches. Every joint position record therefore has identical probability.",
            "independently_checked_three_readout_branches":len(branches),
            "clock_relation":"The two mean exchange energies sum to 2. They are different on these preparations."}


def fit_and_predict(velocities, energies, c):
    def gamma(v, speed):
        return 1/math.sqrt(1-(v/speed)**2)
    def diff_intervals(a,b):
        return a[0]-b[1],a[1]-b[0]
    gammas=[(gamma(v[0],c[1]), gamma(v[1],c[0])) for v in velocities]
    de=diff_intervals(energies[1],energies[0])
    dg=diff_intervals(gammas[1],gammas[0])
    if min(de[0],dg[0])<=0:
        raise ValueError("Two-speed calibration did not resolve a positive fit")
    rest=(de[0]/dg[1],de[1]/dg[0])
    dg_hold=diff_intervals(gammas[2],gammas[1])
    pred=[r*g for r in rest for g in dg_hold]
    observed=diff_intervals(energies[2],energies[1])
    speed_delta=diff_intervals(velocities[2],velocities[1])
    return rest,(min(pred),max(pred)),observed,speed_delta


def run(collider):
    route=read_geometry(collider)
    rng=np.random.default_rng(4293383343)
    ref,c,_=acquisition(1,True,rng)
    readings=[acquisition(j,False,rng) for j in (1,2,10)]
    cases=[r[0] for r in readings]
    bank_count=sum(sum(map(len,r["position_banks_A_B"]))+4 for r in [ref,*cases])
    if bank_count>400 or not c[0]<=.8<=c[1]:
        raise ValueError("Timing control or coverage failed")
    rest,pred,observed,speed_delta=fit_and_predict([r[1] for r in readings], [r[2] for r in readings], c)
    if not pred[1]<0<observed[0] or speed_delta[1]>=0:
        raise ValueError("Held-out energy-speed reversal unresolved")
    return {"board":route["board"],"footprint":TAG,"route_ports":N,"forming_mouths":[route["sites"][i] for i in (SOURCE,PARTNER)],
            "detectors_A_B":[route["sites"][i] for i in DETECTORS],"timed_arc_material_links":4,
            "protocol":"Start from a re-prepared original facing singlet. An upper partner herald selects a single lower at the source. Split that conserved stock along the held cycle and then release. A and B independently timestamp the first upward passage of the local occupation above 1/24 on fresh matching releases. Separate Ramsey quadratures read the packet mean energy. No current reading enters the estimate.",
            "distance_unit":"One material port-link on the registered cycle; there are four links between the apertures. The timed movement is an ensemble density pattern, not a same-trial trajectory or a physical continuum distance.",
            "simulated_conditional_preparations_per_bank":SHOTS,"acquired_banks":bank_count,
            "simultaneous_coverage":"At least 99% over all timing and clock banks, including adaptively placed times, by the stated fixed maximum number of banks. Timings use exact binomial bounds; energy uses a bounded-means interval for each signed quadrature.",
            "signal_speed_control":ref,"assumed_signal_identification":"The timed massless reference tests the proposed calibration for this apparatus. The ordering reversal also excludes any other common positive calibration of pattern speed as timelike speed.",
            "exchange_releases":cases,"exact_position_timing_control":reflected_packets(),
            "trial_rest_energy_from_first_two":show(rest),
            "predicted_third_energy_increment_over_second":show(pred),
            "measured_third_energy_increment_over_second":show(observed),
            "measured_third_speed_increment_over_second":show(speed_delta),
            "massive_timing_control":massive_timing_control(c, sum(map(len,ref["position_banks_A_B"]))+4),
            "result":"The held-out release falsifies the common rest-energy assignment for these packet means and pattern speeds. The original free excitation's rest energy is unmeasured."}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider",type=Path,required=True, help="Original archived collider source or data directory for this comparison")
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    output=json.dumps(run(args.collider),indent=2)+"\n"
    path=HERE/"two-station.json"
    if args.verify:
        if path.read_text()!=output:raise SystemExit("Two-station experiment differs from deposit")
        print("Verified independent timers, energy clocks, signal calibration and withheld prediction.")
    else:
        path.write_text(output)
