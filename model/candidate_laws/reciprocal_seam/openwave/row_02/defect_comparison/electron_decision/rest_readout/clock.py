"""Time a full circuit from charge-position records and read a differential phase on reunion."""

import argparse
from collections import deque
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[8]))
from model.candidate_laws.reciprocal_seam_history.inputs import archive_data, science_module
import sys

import numpy as np
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent
RESEARCH = next(p for p in HERE.parents if (p/"Lean/Geometry").is_dir())

N = 24
INCOMING = 2**26
SEED = 20261202513


def geometry():
    original_arrival = science_module("birth_centroid").original_arrival
    data = archive_data()
    paths = [data/"compact-cells.json", data/"colour-routes.json", HERE.parent/"chamber.json"]
    raw = [path.read_bytes() for path in paths]
    packet, routes, custody = map(json.loads, raw)
    assert sha256(raw[0]).hexdigest() == custody["input_sha256"]["compact-cells.json"]
    assert sha256(raw[1]).hexdigest() == "27e0be495d0a889398fd740d5c5cf228dbf723b18070ceda8d9701b7f765b0e4"
    tag, receiver = custody["fixture"], tuple(custody["receiver"])
    assert (tag, receiver) == (4293383343, (1431127787, 1))
    case = next(c for c in packet["cases"] if c["id"] == tag)
    route = next(r for r in routes["routes"] if r["fixture"] == tag and r["length"] == N)
    ring = [(s["station"], s["port"]) for s in route["sites"]]
    arrival, lookup, actual = original_arrival(case, packet["internal"], receiver)
    assert np.isclose(arrival, custody["receiver_arrival_probability"], atol=1e-14)
    nodes = {lookup[station]+p: (station, p) for station in lookup for p in range(12)}
    start = lookup[receiver[0]]+receiver[1]
    ring_ports = [lookup[s]+p for s,p in ring]
    assert len(set(ring_ports)) == N and all(tuple(sorted((a,b))) in actual
        for a,b in zip(ring_ports,ring_ports[1:]+ring_ports[:1]))
    adj = {i: [] for i in nodes}
    for a,b in sorted(actual):
        adj[a].append(b)
        adj[b].append(a)
    queue, parent = deque([start]), {start: None}
    while queue:
        pos = queue.popleft()
        if pos in ring_ports:
            break
        for peer in adj[pos]:
            if peer not in parent:
                parent[peer] = pos
                queue.append(peer)
    assert pos in ring_ports
    word = []
    while pos is not None:
        word.append(nodes[pos])
        pos = parent[pos]
    word.reverse()
    # Book full exchanges along the short word; the named lower stock remains unique.
    return tag, arrival, word, ring.index(word[-1]), ring, {p.name:sha256(b).hexdigest() for p,b in zip(paths,raw)}


def analyzer(target, root):
    """Native neighboring splitters collect a unit complex profile onto one port."""
    operate = science_module("birth_zero_exchange").operate
    phase = np.exp(-1j*np.angle(target))
    amplitudes = abs(target).copy()
    gates = []
    for j in range(N-1,0,-1):
        a, b = (root+j-1)%N, (root+j)%N
        length = np.hypot(amplitudes[a], amplitudes[b])
        if length > 0:
            gates.append((a,b,amplitudes[a]/length,amplitudes[b]/length))
            amplitudes[a], amplitudes[b] = length, 0
    point = np.eye(N, dtype=complex)[root]
    decode = lambda state: operate(state*phase, gates)
    prepare = lambda: operate(point, gates, inverse=True)*phase.conjugate()
    np.testing.assert_allclose(decode(target),point,atol=2e-13)
    np.testing.assert_allclose(prepare(),target,atol=2e-13)
    return prepare, decode


def run():
    tag, arrival, word, root, ring, hashes = geometry()
    q, x = 2*np.pi/N, np.arange(N)-root
    character = np.exp(1j*q*x)
    shift = np.roll(np.eye(N),1,axis=0)
    h = np.eye(N)-(shift+shift.T)/2
    parity = np.diag((-1.0)**x)
    np.testing.assert_array_equal(parity@h@parity, 2*np.eye(N)-h)
    low = (character + character**2)/sqrt(2*N)
    high = parity@low.conj()
    assert abs(np.vdot(low,high)) < 1e-13
    prepared = {label: analyzer(state,root)[0]() for label,state in (("low",low),("high",high))}
    rng = np.random.default_rng(SEED)

    def position_bank(state, duration):
        arrivals = int(rng.binomial(INCOMING, arrival))
        p = abs(expm(-1j*h*duration)@state)**2
        counts = rng.multinomial(arrivals,p)
        moment = (counts@character)/arrivals
        return {"incoming_births":INCOMING,"receiver_hits":arrivals,
                "port_counts":counts.tolist()}, moment

    # Set the reunion from the first harmonic of measured position counts.
    # Initial and final location profiles on both banks issue all 24 outcomes.
    # The maximum possible beat over neighboring characters is 2 sin(π/N),
    # which fixes the phase branch over ten exposures without a rest-energy input.
    clocks, rates = {}, []
    for label, state in prepared.items():
        start, m0 = position_bank(state,0)
        end, m1 = position_bank(state,10)
        rate = np.angle(m1*m0.conjugate())/10
        assert 0 < rate < 2*np.sin(q/2)
        clocks[label] = {"start":start,"ten_exposures":end,"measured_pattern_rate":rate}
        rates.append(rate)
    t = 2*np.pi/np.mean(rates)
    true_rate = np.cos(q)-np.cos(2*q)
    true_t = 2*np.pi/true_rate
    # An independent check bounds all eight measured Fourier components (each
    # in [-1,1]) jointly at 99%. Convert a component rectangle to a phase disk.
    for label, clock in clocks.items():
        errors = []
        for key in ("start","ten_exposures"):
            bank = clock[key]
            m = np.array(bank["port_counts"])@character/bank["receiver_hits"]
            component = sqrt(2*log(1600)/bank["receiver_hits"])
            errors.append(np.arcsin(sqrt(2)*component/abs(m)))
        rate, d = clock["measured_pattern_rate"],sum(errors)/10
        clock["lap_duration_interval_99"] = [2*np.pi/(rate+d),2*np.pi/(rate-d)]
        assert clock["lap_duration_interval_99"][0] < true_t < clock["lap_duration_interval_99"][1]

    equal = (low+high)/sqrt(2)
    evolve = expm(-1j*h*t)
    psi = evolve@analyzer(equal,root)[0]()
    visibility = abs(np.vdot(low,evolve@low))**2
    np.testing.assert_allclose(abs(evolve@low)**2,abs(evolve@high)**2,atol=3e-13)
    # Independently compiled X/Y receiver circuits supply both quadratures.
    # The ± outputs and explicit rejected subspace keep any timing leakage.
    def read(state):
        axes = {}
        for label, ph in (("X",1),("Y",1j)):
            probabilities = []
            for sign in (1,-1):
                target = (low+sign*ph*high)/sqrt(2)
                decoded = analyzer(target,root)[1](state)
                probabilities.append(float(abs(decoded[root])**2))
            remainder = 1-sum(probabilities)
            assert remainder > -2e-12
            p = np.maximum([*probabilities, remainder],0)
            p /= sum(p)
            accepted = int(rng.binomial(INCOMING,arrival))
            counts = rng.multinomial(accepted,p)
            axes[label] = {"incoming_births":INCOMING,"receiver_hits":accepted,
                           "plus":int(counts[0]),"minus":int(counts[1]),"outside_code":int(counts[2]),
                           "probabilities":[float(a) for a in p]}
        return axes
    readings = read(psi)
    idle = read(analyzer(equal,root)[0]())
    reversed_bias = read(evolve@analyzer((low-high)/sqrt(2),root)[0]())
    quadrature = {label:(bank["plus"]-bank["minus"])/bank["receiver_hits"] for label,bank in readings.items()}
    measured = np.angle(quadrature["X"]-1j*quadrature["Y"])
    predicted = np.angle(np.exp(1j*(np.cos(q)+np.cos(2*q))*t))
    radius = np.hypot(*[sqrt(2*log(400)/b["receiver_hits"]) for b in readings.values()])
    halfwidth = np.arcsin(radius/np.hypot(quadrature["X"],quadrature["Y"]))
    assert 0 < measured-halfwidth <= predicted <= measured+halfwidth < np.pi
    assert readings["X"]["plus"] < readings["X"]["minus"] and idle["X"]["minus"] == 0
    assert reversed_bias["X"]["plus"] > reversed_bias["X"]["minus"]
    # Independent spectral implementation including the spanning guide + controls.
    omega = 1-np.cos(np.arange(N)*q)
    planewaves = np.exp(1j*q*np.outer(x,np.arange(N)))/sqrt(N)
    np.testing.assert_allclose(evolve, (planewaves*np.exp(-1j*t*omega))@planewaves.conj().T, atol=3e-13)
    # A scalar per occupied stock is an exact common phase for both coherent
    # alternatives through every operation in this one-stock experiment.
    for offset in (0,1,2,7.25):
        shifted = expm(-1j*t*(h+offset*np.eye(N)))@equal
        np.testing.assert_allclose(shifted,np.exp(-1j*t*offset)*psi,atol=4e-12)
    return {"fixture":tag,"named_receiver":list(word[0]),"custody_word_to_guide":word,
            "ring_ports_in_order":ring,"receiver_probability_per_birth":arrival,
            "input_sha256":hashes,"free_generator":"I−(T+T†)/2, weak-upper reference",
            "seed":SEED,"clock_banks":clocks,"reunion_exposure_from_position_banks":t,
            "exact_complete_lap_exposure":true_t,"exact_pattern_speed_ports_per_exposure":N/true_t,
            "conditional_return_code_probability":float(visibility),
            "coherent_reunion":readings,"idle":idle,"source_pi_bias_control":reversed_bias,
            "reunion_relative_phase_rad":measured,"phase_interval_joint_99":[measured-halfwidth, measured+halfwidth],
            "predicted_wrapped_guide_phase_at_position_scheduled_reunion":predicted,
            "guide_phase_at_exact_complete_lap":float(np.angle(np.exp(1j*(np.cos(q)+np.cos(2*q))*true_t))),
            "proper_time_only_prediction_for_identical_inferred_paths_rad":0,
            "vacuum_relative_bulk_rest_energy":None,
            "scope":"Both alternatives carry one received lower stock. Complete individual port-position laws coincide at every exposure. These ensemble positions alone cannot establish different proper times of two bulk trajectories. A measured differential phase changes with the translation bands. A scalar offset on this sector cancels from every issued interferometer arm."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = json.dumps(run(),indent=2)+"\n"
    path = HERE/"clock.json"
    if args.write:
        path.write_text(receipt)
    else:
        assert receipt == path.read_text()
    print("Verified timed reunion, differential phase, sign controls and indistinguishable energy offsets.")
