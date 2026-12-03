"""Two-station, single-stock arrival records on the Level 202 strict forming pair."""

import argparse
from collections import deque
import hashlib
import json
import math
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[7]))
from model.candidate_laws.reciprocal_seam_history.inputs import tile_bytes

import numpy as np
from scipy.linalg import eigh


HERE = Path(__file__).resolve().parent
TILE_SHA = "5b2dd1d617b3b8d2d4d9a3ac8e63960f9452390faf55b7cd200ec60a483b3413"
SHOTS = 2**23
CONFIRM_SHOTS = 2**34
DURATION = 16
PERIODS = (0.5, 1.0)
LAUNCH_PHASES = (("0", 1), ("pi/2", 1j), ("pi", -1))


def chain_distance(edges, start, destination):
    queue = deque([(start, 0)])
    seen = {start}
    adjacency = {}
    for a, b in edges:
        adjacency.setdefault(a, []).append(b)
        adjacency.setdefault(b, []).append(a)
    while queue:
        current, length = queue.popleft()
        if current == destination:
            return length
        for nxt in adjacency[current]:
            if nxt not in seen:
                seen.add(nxt)
                queue.append((nxt, length + 1))
    raise ValueError("Unconnected detector station")


def apparatus(tile):
    data = tile_bytes(tile)
    if hashlib.sha256(data).hexdigest() != TILE_SHA:
        raise ValueError("Native cut differs from registered source")
    geometry = json.loads(data)
    case = next(c for c in geometry["cases"] if c["id"] == 4293383343)
    cells = [i for i, c in enumerate(case["cells"]) if c["ring"] <= 3]
    if cells != list(range(19)):
        raise ValueError("Unexpected radius-three cut")
    addresses = [case["cells"][i]["offset"] for i in cells]
    outside = [(i, p, j, q) for i, p, j, q in case["gateways"] if i in cells and j in cells]
    seams = [(12*i+p, 12*i+q) for i in cells for p, q in geometry["internal"]]
    seams.extend((12*i+p, 12*j+q) for i, p, j, q in outside)
    owners = [(i, j) for i, _, j, _ in outside]
    size = 12*len(cells)
    h = np.zeros((size, size))
    for a, b in seams:
        h[a, a] += 0.5
        h[b, b] += 0.5
        h[a, b] -= 0.5
        h[b, a] -= 0.5
    source = case["source"]["gateway"]
    partner = 12*case["partner_cell"] + case["partner"]["gateway"]
    start = addresses.index(case["formation"]["receiver_offset"])
    ((_, _, _, in_port),) = [edge for edge in outside if edge[0] == 0 and edge[2] == start]
    # B is the receiving side of the already calibrated boundary-crossing
    # contact. C is the lowest addressed ring-three neighbour of B.
    near = addresses.index(1431127785)
    far = min((j for i,j in owners if i == near and case["cells"][j]["ring"] == 3),
              key=addresses.__getitem__)
    distances = [chain_distance(owners, start, i) for i in (near, far)]
    if distances != [1, 2] or (source, partner) not in seams:
        raise ValueError("Wrong start-to-stop ruler or forming engagement")
    return h, addresses, source, partner, start, in_port, (near, far), distances


def monitor(states, stop, propagator, period):
    # Columns are accepted starts in separate preparations. A failed stop
    # read removes amplitude at this whole station. Preserve its norm so each
    # new probability is a first-click probability relative to the initial A+.
    states = states.copy()
    probabilities = []
    unmonitored = states.copy()
    terminal = []
    for _ in range(round(DURATION/period)):
        states = propagator @ states
        probabilities.append(np.sum(abs(states[stop])**2, axis=0))
        states[stop] = 0
        unmonitored = propagator @ unmonitored
        terminal.append(np.sum(abs(unmonitored[stop])**2, axis=0))
    first = np.array(probabilities)
    np.testing.assert_allclose(first.sum(axis=0) + np.sum(abs(states)**2, axis=0), 1, atol=1e-11)
    return first, np.array(terminal)


def rng_for(*keys):
    value = "/".join(map(str, keys)).encode()
    return np.random.default_rng(int.from_bytes(hashlib.sha256(value).digest()[:8], "big"))


def time_readings(first, terminal, start_probability, distance, period, keys, confirm):
    # Only the primary B timing uses a larger, independently seeded acquisition
    # to resolve all three conditional means selected from the pilot.
    shots = CONFIRM_SHOTS if confirm else SHOTS
    rng = rng_for("native-flight-202-confirm" if confirm else "native-flight-202-v1", *keys)
    a_hits = int(rng.binomial(shots, start_probability))
    # Each first A+ is the same conserved negative weak stock. A missed
    # start cannot enter the histogram, and a missed stop is counted.
    probabilities = np.r_[first, max(0, 1-sum(first))]
    counts = rng.multinomial(a_hits, probabilities/probabilities.sum())
    times = period*np.arange(1, len(first)+1)
    successes = sum(counts[:-1])
    if successes == 0:
        raise ValueError("Unresolved stop detector. Increase trial budget before interpreting it.")
    avg = times @ counts[:-1] / successes
    exact = times @ first / sum(first)
    # A conditional multinomial sample of independently detected delays,
    # each in [period,DURATION]. Bound all 24 histogram means together.
    hw = (DURATION-period) * math.sqrt(math.log(2*24/.005)/(2*successes))
    return {"launches": shots, "A_clicks": a_hits,
            "B_or_C_first_clicks_after_A_by_elapsed_bin": [int(c) for c in counts[:-1]],
            "A_clicks_without_stop_by_window": int(counts[-1]),
            "total_joint_clicks": int(successes),
            "conditional_stop_probability_native_instrument": round(float(sum(first)), 9),
            "conditional_measured_delay_mean": round(float(avg), 7),
            "conditional_predicted_delay_mean": round(float(exact), 7),
            "conditional_measured_delay_99p5_simultaneous_hw": math.ceil(hw*1e7)/1e7,
            "outward_speed_proxy_interval_99p5": [
                math.floor(distance/(avg+hw)*1e8)/1e8,
                math.ceil(distance/(avg-hw)*1e8)/1e8],
            "external_links_over_conditional_measured_delay": round(float(distance/avg), 7),
            "external_links_over_conditional_predicted_delay": round(float(distance/exact), 7),
            "predicted_first_click_probability_by_bin": [round(float(p), 10) for p in first],
            "terminal_only_occupancy_on_independent_unmonitored_replicas_by_bin":
                [round(float(p), 10) for p in terminal]}


def envelope_readings(terminal, start_probability, keys):
    # One stop query per accepted preparation, at a timestamp drawn uniformly
    # in advance. No repeated failed observations act on the travelling packet.
    rng = rng_for("native-flight-202-envelope", *keys)
    a_hits = int(rng.binomial(SHOTS, start_probability))
    allocated = rng.multinomial(a_hits, np.full(len(terminal), 1/len(terminal)))
    hits = rng.binomial(allocated, terminal)
    times = .5*np.arange(1,len(hits)+1)
    comparison = []
    for cutoff in (8,16):
        active = times <= cutoff
        n = int(sum(hits[active]))
        centre = np.dot(times[active], hits[active]) / n
        ideal = np.dot(times[active], terminal[active]) / sum(terminal[active])
        comparison.append({"censor_at":cutoff,"clicks":n,
                           "empirical_occupancy_time_centroid":round(float(centre),7),
                           "model_occupancy_time_centroid":round(float(ideal),7)})
    return {"launches":SHOTS, "accepted_starts":a_hits,
            "single_stop_queries_by_time":[int(n) for n in allocated],
            "stop_clicks_by_time":[int(n) for n in hits], "centroids":comparison}


def start_energy_control(posterior, stop, step, h, energies, eigenvectors, first):
    # The cumulative effect of a recorded miss at each stop exposure.
    missed = step.copy()
    missed[stop, :] = 0
    propagation = np.linalg.matrix_power(missed, round(DURATION/.5))
    effect = np.eye(len(h)) - propagation.conj().T @ propagation
    direct = np.real(np.sum(posterior.conj()*(effect@posterior),axis=0))
    np.testing.assert_allclose(direct, first.sum(axis=0), atol=2e-12)
    after = np.zeros(posterior.shape[1])
    # A full unsorted-energy measurement before flight preserves coherence
    # inside a degenerate eigenspace, removing only cross-energy terms.
    starts = np.r_[0,np.flatnonzero(np.diff(energies)>1e-10)+1,len(energies)]
    for i, j in zip(starts[:-1],starts[1:],strict=True):
        plane = eigenvectors[:,i:j]
        one = plane @ (plane.T @ posterior)
        after += np.real(np.sum(one.conj()*(effect@one),axis=0))
    diff = direct-after
    if not np.all(abs(diff)>1e-4):
        raise ValueError("Preflight energy-projector control is unresolved")
    return {"positive_stop_effect_commutator_with_H_frobenius_norm":round(float(np.linalg.norm(
            h@effect - effect@h)),8),
            "A_accepted_stop_probability_without_intervening_energy_measurement":np.round(direct,9).tolist(),
            "A_accepted_stop_probability_with_intervening_nonselective_energy_measurement":np.round(after,9).tolist(),
            "energy_measurement":"Resolve the full cut's exchange spectrum immediately after whole-A acceptance, then discard the energy label. This comparison changes the stop probability and hence the selected population. The independent energy clock on replicas gives the mean over all A-accepted preparations."}

def run(tile):
    h, addresses, source, partner, start, in_port, dests, distances = apparatus(tile)
    values, basis = eigh(h)

    def evolution(t):
        return (basis * np.exp(-1j*t*values)) @ basis.T

    at_start = []
    for _, phase in LAUNCH_PHASES:
        state = np.zeros(len(h), dtype=complex)
        state[[source, partner]] = (1/math.sqrt(2), -phase/math.sqrt(2))
        at_start.append(evolution(4) @ state)
    arrivals = np.stack(at_start, axis=1)
    results = {}
    for read, aperture in (("entry_port", [12*start+in_port]),
                           ("whole_cell", list(range(12*start,12*start+12)))):
        projected = np.zeros_like(arrivals)
        projected[aperture] = arrivals[aperture]
        start_prob = np.sum(abs(projected)**2, axis=0)
        if np.any(start_prob < 1e-6):
            raise ValueError("A+ probability too small for joint read")
        posterior = projected / np.sqrt(start_prob)
        gram = abs(posterior.conj().T @ posterior)**2
        if read == "entry_port":
            np.testing.assert_allclose(gram, 1, atol=1e-12)
        results[read] = {"start_click_probability_by_phase": [round(float(v), 9) for v in start_prob],
                         "post_start_fidelities": np.round(gram, 10).tolist(), "stops": []}
        for destination, distance in zip(dests, distances, strict=True):
            stop = slice(12*destination, 12*destination+12)
            for period in PERIODS:
                first, terminal = monitor(posterior, stop, evolution(period), period)
                if read == "entry_port":
                    np.testing.assert_allclose(first, first[:, [0]]*np.ones((1,3)), atol=1e-12)
                primary = read == "whole_cell" and distance == 1 and period == .5
                if primary:
                    results[read]["B_preflight_energy_control"] = start_energy_control(
                        posterior, stop, evolution(period), h, values, basis, first)
                data = {phase:time_readings(first[:, i], terminal[:, i], start_prob[i], distance,
                                            period,(read, addresses[destination],period,phase),primary)
                        for i,(phase, _) in enumerate(LAUNCH_PHASES)}
                if period == .5 and read == "whole_cell":
                    for i, (phase, _) in enumerate(LAUNCH_PHASES):
                        data[phase]["random_single_stop_envelope"] = envelope_readings(
                            terminal[:, i], start_prob[i], (addresses[destination],phase))
                results[read]["stops"].append({"destination_station": addresses[destination],
                    "distance_external_links": distance, "probe_period": period,
                    "time_centres_after_A": [period*i for i in range(1, 1+int(DURATION/period))],
                    "launch_phases": data})
    near_result = results["whole_cell"]["stops"][0]["launch_phases"]
    lo, mid, hi = [near_result[k]["outward_speed_proxy_interval_99p5"] for k in ("pi","pi/2","0")]
    if not (lo[1] < mid[0] and mid[1] < hi[0]):
        raise ValueError("The primary graph-speed comparisons are unresolved")
    # The fraction (mid-lo)/(hi-lo) increases with mid and decreases in
    # both lo and hi. These are conservative interval extrema.
    pos = ((mid[0]-lo[1])/(hi[1]-lo[1]), (mid[1]-lo[0])/(hi[0]-lo[0]))
    return {"fixture":4293383343, "geometry_sha256":TILE_SHA,
            "source_partner_mouths":[[addresses[source//12], source%12],[addresses[partner//12],partner%12]],
            "start_station_and_entry_port":[addresses[start], in_port],
            "stop_stations_B_C":[addresses[i] for i in dests], "distances_external_links":distances,
            "ports":len(h),"native_seams":int(np.count_nonzero(np.triu(h,1))),
            "launch_phase_order":[label for label,_ in LAUNCH_PHASES], "A_interrogation_at":4,
            "stop_censoring_window_exposures":DURATION, "standard_shots_per_setting":SHOTS,
            "primary_confirmation_shots_per_setting":CONFIRM_SHOTS,
            "two_station_settings":24,"single_terminal_query_settings":6,
            "preparations_total":27*SHOTS+3*CONFIRM_SHOTS,
            "acquisition":"Seeded binomial/multinomial samples of independent virtual trials from the finite graph probabilities; counts are acquired in aggregate. The large three-arm confirmation has independent seeds after the pilot. Simultaneous 99.5% conditional first-delay mean bounds on all 24 monitored arms permit a further 0.5% error budget for independent clock comparisons.",
            "primary_whole_cell_B_speed_fraction_of_middle_between_extremes":
                [math.floor(pos[0]*1e7)/1e7,math.ceil(pos[1]*1e7)/1e7],
            "construction":"Open registered homogeneous exchange on the radius-three material cut, blank collars, upper background and one conserved weak-down reading. Each phase pulse acts on the original partner mouth at launch. An independent ideal exposure clock schedules A and the selected B or C detector. One native enrollment is the graph ruler. Compared arm endpoints are the original source and forming partner, not extra charges.",
            "same_stock_read":"Projective start click at exposure 4. Matched trials use an entry-port or a coherent full-cell yes. After acceptance the stock is never replaced. Each trial tests just one destination at regular intervals until a stop or censoring. The two destinations and cadences use independent preparations.",
            "scope":"Bin-centre travel times and link/delay are first-detection statistics on the gated ensemble. The stop register disturbs the flight on each failed read, early and missed stops select the sample, alternate internal routes exist, and an external-link ruler and apparatus exposures do not supply an effective spatial length, proper time or invariant signal speed.",
            "results":results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tile", type=Path, default=None, help="Optional original compact-cell table; defaults to the authenticated RER wiring")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    path = HERE / "flight.json"
    out = json.dumps(run(args.tile), indent=2)+"\n"
    if args.verify:
        if path.read_text() != out:
            raise SystemExit("Two-station acquisition differs from deposit")
        print("Verified joint two-station arrivals, retained tag, failed-stop counts and start-pointer controls.")
    else:
        path.write_text(out)


if __name__ == "__main__":
    main()
