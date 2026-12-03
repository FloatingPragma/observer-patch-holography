"""Prepare a narrow input before an open-contact release on two Level 13 guides."""


import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import pi, sqrt
from pathlib import Path

from model.candidate_laws.reciprocal_seam_history.inputs import archive_checkout
import subprocess
import tempfile

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import expm_multiply

from .bound_pair_collision import bound_modes, graph_h, three_states
from .low_momentum_ledger import OUT as CALIBRATION, TOLERANCE
from .support_recoil import BASE, HOPS, SHOTS


OUT = Path(__file__).with_name("narrow-open-release.json")
ECHO = Path(__file__).with_name("open_release_echo.mjs")
FILTER_TIMES = 2. ** np.arange(-4, 6)
PROBE_TIME = 4.


def audit_ruler(panel):
    # Carrier positions come from another reader of the archived Level 13
    # wiring. No detector phase or guide-spectrum fit enters that reader.
    center = panel["birth"]["source_offset"]
    ring = list(dict.fromkeys(s for s, _ in panel["ring_material_ports"]))
    with tempfile.TemporaryDirectory() as tmp:
        outfile = Path(tmp) / "survey.json"
        subprocess.run(["node", "tools/slice.mjs", "--board", "l13", "--station",
                        str(center), "--radius", str(len(ring)//2 + 1), "--output", str(outfile)],
                       check=True, capture_output=True, cwd=archive_checkout())
        archive = outfile.read_bytes()
    survey = json.loads(archive)
    coords = {x["offset"]: x for x in survey["nodes"]}
    paths = [set((a, b)) for a, b in zip(ring, ring[1:] + ring[:1])]
    for edge in paths:
        a, b = sorted(edge)
        for source, target in ((a, b), (b, a)):
            assert any(x["offset"] == target and x["verified"] and x["peer_enrolled"]
                       and x["enrolled"] for x in coords[source]["neighbors"])
    lengths = []
    for i, j in combinations(range(len(ring)), 2):
        a, b = coords[ring[i]], coords[ring[j]]
        direct = np.linalg.norm(np.asarray(a["world"]) - b["world"]) / survey["geometry"]["local_scale"]
        tangent = np.linalg.norm(np.asarray(a["tangent"]) - b["tangent"])
        assert abs(direct-tangent) < 1e-8
        lengths.append({"stations": [ring[i], ring[j]],
                        "shorter_cycle_gateway_count": min(j-i, len(ring)-j+i),
                        "carrier_chord_in_local_units": direct})
    stations = sorted(coords)
    rank = {s:i for i,s in enumerate(stations)}
    booked = []
    neighbours = {s:set() for s in stations}
    for source in stations:
        for edge in coords[source]["neighbors"]:
            target = edge["offset"]
            if target not in rank or not edge["verified"] or not edge["peer_enrolled"] or not edge["enrolled"]:
                continue
            neighbours[source].add(target)
            if source < target:
                booked.append((rank[source],edge["slot"],rank[target],edge["reverse_slot"]))
    assert all(source in neighbours[target] for source in stations for target in neighbours[source])
    optical = subprocess.run(["node", str(ECHO)], check=True, capture_output=True, cwd=archive_checkout(), text=True,
                             input=json.dumps(dict(stations=stations,ports=booked,mounts=ring)))
    optical = json.loads(optical.stdout)
    rng = np.random.default_rng(center)
    for v, read in zip(lengths,optical["echoes"],strict=True):
        assert v["stations"] == read["stations"]
        p = np.array(read["weights"])
        counts = rng.multinomial(SHOTS,np.r_[p,max(0.,1-p.sum())])
        support = int(np.flatnonzero(p)[0])
        hits = np.flatnonzero(counts[:-1])
        assert len(hits) and hits[0] == support
        first = int(hits[0])
        delay = read["replyDelay"]
        source, target = v["stations"]
        dist = {source:0}
        queue = [source]
        for station in queue:
            for peer in neighbours[station]:
                if peer not in dist:
                    dist[peer] = dist[station]+1
                    queue.append(peer)
        assert first == 2*dist[target]+delay
        v["echo_half_round_trip_ticks"] = (first-delay)//2
        v["echo_receipts"] = {"launch":0,"reply_delay":delay,"first_return":first,
                              "counts_by_tick":counts[:-1].tolist(),"no_reply":int(counts[-1])}
    edges = [v["carrier_chord_in_local_units"] for v in lengths if v["echo_half_round_trip_ticks"] == 1]
    scale = float(np.mean(edges))
    residual = [v["carrier_chord_in_local_units"] / (scale*v["echo_half_round_trip_ticks"])-1
                for v in lengths if v["echo_half_round_trip_ticks"] > 1]
    return {"station_order": ring, "representative_positions_world": [coords[i]["world"] for i in ring],
            "local_unit_in_unit_sphere_radii": survey["geometry"]["local_scale"],
            "survey_sha256":sha256(archive).hexdigest(), "optical_engine_sha256":optical["engine_sha256"],
            "survey_patch_stations":len(stations), "reciprocal_gateways":len(booked),
            "edge_fitted_scale": scale, "held_out_largest_fractional_residual": max(map(abs, residual)),
            "held_out_mean_absolute_fractional_residual": float(np.mean(np.abs(residual))),
            "pair_comparisons": lengths,
            "scope": "Carrier chord and first returns from mounted calibration transponders with a supplied drive clock, not proper radar to the released tag."}


def replay(panel, cal, rng):
    route = [tuple(i) for i in panel["ring_material_ports"]]
    n = len(route)
    stub = tuple(panel["opened_side_port"])
    edges = panel["restored_native_contacts"]
    assert len(edges) == 1
    port = route.index(next(tuple(i) for i in edges[0] if tuple(i) != stub))
    sites, energies, bound = bound_modes(n)
    coords, index = three_states(n+1, list(combinations(range(n+1), 2)))
    dim = len(coords)
    rim = [(i, (i+1)%n) for i in range(n)]
    base = graph_h(coords, index, rim)
    side = graph_h(coords, index, rim+[(port,n)]) - base
    I = eye(dim, format="csr")
    ids = np.arange(n)
    phase = 2*pi*ids/n
    signed = (ids+n//2)%n-n//2
    W = np.exp(1j*phase[:, None]*ids)/sqrt(n)
    ix, parity = [], []
    for a, b, c in coords:
        x,y,z = [(i+1)%n if i<n else n for i in (a,b,c)]
        ix.append(index[min(x,y),max(x,y),z])
        parity.append(1 if x<y else -1)
    T = coo_matrix((parity,(ix,np.arange(dim))),shape=(dim,dim)).tocsr()
    assert (base@T-T@base).nnz == 0
    assert (side@T-T@side).nnz > 0
    mode = 1
    k = phase[mode]
    free = base + HOPS*(2*I-np.exp(1j*k)*T-np.exp(-1j*k)*T.T)
    opened = free + side
    pair_index = {ab:i for i,ab in enumerate(sites)}
    on = [(a,b,c) for a,b,c in coords if n not in (a,b,c)]
    keep = [index[r] for r in on]
    row = [pair_index[a,b] for a,b,c in on]
    col = [c for a,b,c in on]
    start = np.zeros(dim, dtype=complex)
    start[keep] = bound[row,0]*W[col,mode]
    exclusion = float(np.linalg.norm(start)**2)
    start /= sqrt(exclusion)
    np.testing.assert_allclose(T@start,np.exp(-1j*k)*start,atol=1e-12)
    # Target set by independently prepared bare guide: the bound pair at
    # rest plus the one-stock colour line in bin +1, with the support at rest.
    center = float(energies[0] + 16 + 1 - np.cos(k))
    centered = opened - center*I
    ref = cal["displacement_calibrations"]
    P,C,S = [np.array([row["velocity_calibrated_momentum_proxy"] for row in ref[key]["measured"]])
             for key in ("bound_pair","colour_reference","moving_support")]
    expected = P[0]+C[1]+S[0]
    sum_intervals = P[:,None,None,:]+C[None,:,None,:]+S[None,None,:,:]
    disagree = ((sum_intervals[:,:,:,2] < expected[0]-TOLERANCE) |
                (sum_intervals[:,:,:,0] > expected[2]+TOLERANCE))
    a,b,c = signed[:,None,None],signed[None,:,None],signed[None,None,:]
    low = (abs(a)<=2)&(abs(b)<=2)&(abs(c)<=2)
    bad_label = (a+b+c!=mode)&(a!=-n//2)&(b!=-n//2)&(c!=-n//2)

    def support_read(state):
        full = [state]
        for _ in range(n-1):
            full.append(T@full[-1])
        np.testing.assert_allclose(T@full[-1],state,atol=1e-12)
        full = np.asarray(full)*np.exp(1j*k*ids[:,None])/sqrt(n)
        return np.fft.fft(full,axis=0)/sqrt(n)

    def material_read(v):
        z = np.zeros((len(sites),n), complex)
        z[row,col] = v[keep]
        return bound.conj().T@z@W.conj()

    # The rail band test is a two-outcome effect on the excluded material
    # sector, not necessarily an orthogonal projector there. Its coherent
    # selective update can be made by flagging local-exclusion in an
    # extended bank after a projection on the three independent rails.
    def prepare_low(state):
        shifted = support_read(state)
        receipt = np.zeros(dim, complex)
        first_pass = 0.
        for q,v in enumerate(shifted):
            weights = material_read(v)*low[:,:,q]
            first_pass += float(np.linalg.norm(weights)**2)
            projected = bound@weights@W.T
            receipt[keep] += projected[row,col]
        final_pass = float(np.linalg.norm(receipt)**2)
        assert 0 < final_pass <= first_pass+1e-12 <= 1+2e-12
        assert abs(np.vdot(state,receipt)-first_pass)<1e-11
        return receipt/sqrt(final_pass),first_pass,final_pass

    def measure(state):
        # Support, bound pair and colour tags are separately projected.
        shifted = support_read(state)
        support = np.sum(abs(shifted)**2,axis=1)
        rates = np.zeros((n,n,n))
        for q,v in enumerate(shifted):
            rates[:,:,q] = abs(material_read(v))**2
        assert rates[(a+b+c)%n!=mode].sum() < 1e-18
        assert abs(support.sum()-1)<2e-10
        assert np.all(rates.sum(axis=(0,1)) <= support+1e-12)
        prob = np.r_[rates.ravel(),max(0,1-rates.sum())]
        counts = rng.multinomial(SHOTS,prob/prob.sum())
        tab = counts[:-1].reshape(rates.shape)
        support_counts = rng.multinomial(SHOTS,support/support.sum())
        ph = expm_multiply(-1j*PROBE_TIME*centered,state)
        xy = np.array([np.vdot(state,ph).real,np.vdot(state,ph).imag])
        bright = rng.binomial(SHOTS,np.clip((1+xy)/2,0,1))
        return {
            "joint_pair_colour_support_receipts": [[int(i),int(j),int(q),int(tab[i,j,q])]
                                                    for i,j,q in np.argwhere(tab)],
            "outside_bound_detector": int(counts[-1]),
            "intact_low_count": int(tab[low].sum()),
            "motion_sum_failures": int(tab[disagree].sum()),
            "motion_sum_failures_within_low_window": int(tab[disagree&low].sum()),
            "ordinary_signed_failures_excluding_Nyquists": int(tab[bad_label].sum()),
            "separate_support_counts": support_counts.tolist(),
            "open_generator_Ramsey_X_Y_counts": bright.tolist(),
            "rms_target_detuning_operator_diagnostic": float(np.linalg.norm(centered@state)),
            "mean_target_detuning_operator_diagnostic": float(np.vdot(state,centered@state).real),
        }
    dwell = n/2+2
    results = []
    state = start.copy()
    total_pass = 1.
    branches = [("unfiltered", state, total_pass, [], [])]
    steps = []
    attempts = SHOTS
    for t in FILTER_TIMES:
        both = (state + expm_multiply(-1j*t*centered,state))/2
        p = float(np.linalg.norm(both)**2)
        assert 0<p<=1+1e-12
        passes = int(rng.binomial(attempts,min(p,1.)))
        steps.append({"enrolled_starts":attempts,"bright_admissions":passes,"duration":t})
        attempts = passes
        state = both/sqrt(p)
        total_pass *= p
        if t in (4.,32.):
            branches.append((f"filter_through_{int(t)}", state, total_pass, list(steps), []))
        if t == 4.:
            low_start,band,valid = prepare_low(state)
            low_attempt = int(rng.binomial(attempts,band))
            allowed = int(rng.binomial(low_attempt,min(1.,valid/band)))
            branches.append(("filter_through_4_then_low_source", low_start,total_pass*valid,list(steps),[
                {"stage":"intact_low_rail_flag","starts":attempts,"admitted":low_attempt},
                {"stage":"material_local_exclusion_flag","starts":low_attempt,"admitted":allowed},
            ]))
    for label, inp, expected_pass, bookings, flags in branches:
        src = measure(inp)
        end = measure(expm_multiply(-1j*dwell*centered,inp))
        # All phase filters are functions of the same already-open operator.
        for key in ("rms_target_detuning_operator_diagnostic", "mean_target_detuning_operator_diagnostic"):
            assert abs(src[key]-end[key])<5e-10
        closed_control = measure(expm_multiply(-1j*dwell*(free-center*I),inp))
        results.append({"preparation":label,"phase_filter_receipts":bookings,"additional_source_flags":flags,
                        "operator_admission_probability_before_release":expected_pass,
                        "launch":src,"held_open_end":end,
                        "side_removed_after_preparation_control":closed_control})
    # Removing the side after preparation is an active intervention. The
    # pure no-side unfiltered control must leave the support where it started.
    assert results[0]["side_removed_after_preparation_control"]["separate_support_counts"][0] == SHOTS
    return {"birth":panel["birth"],"ring_ports":n,"mount":edges[0],"dwell_exchange_units":dwell,
            "bare_energy_target_exchange_units":center,"incoming_exclusion_admission":exclusion,
            "cohorts":results,"ruler_audit":audit_ruler(panel)}


def run():
    raw = BASE.read_bytes()
    draws = CALIBRATION.read_bytes()
    cal = json.loads(draws)
    assert cal["geometry_input_sha256"] == sha256(raw).hexdigest()
    rng = np.random.default_rng(202612031042)
    return {
        "scope": "Already-open mobile-contact comparison on archived Level 13 circuit geometry. Added coherent filter and moving support. Simulated detector counts, not archived events.",
        "collision_input_sha256": sha256(raw).hexdigest(),
        "displacement_input_sha256": sha256(draws).hexdigest(),
        "shots_per_bank": SHOTS,
        "open_generator_Ramsey_duration": PROBE_TIME,
        "cohorts": [replay(p,c,rng) for p,c in zip(json.loads(raw)["panels"],cal["runs"],strict=True)],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    archive_checkout()
    body = json.dumps(run(), indent=2, allow_nan=False)+"\n"
    if args.verify:
        assert body == OUT.read_text()
        print("Verified open-source admission, untrimmed release receipts, and both archive ruler placements.")
    else:
        OUT.write_text(body)
