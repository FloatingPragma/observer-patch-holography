"""Time native classical feedback on a three-station message apparatus."""

import math
import json
import numpy as np
from scipy.spatial.transform import Rotation
from common import USB, archive_json, digest, result
from model.candidate_laws.mamenas_visser import candidate as law

N = 12288
LIMIT = 96
SPINS = 2**18
E = np.eye(3)
GEN = law.generators(*law.port_vectors())


def network():
    cfg = archive_json("protocol.json")
    gates = USB / "L0.gates"
    assert (
        digest(gates)
        == json.loads((USB / "manifest.json").read_text())["files"][gates.name][
            "sha256"
        ]
    )
    root = cfg["root_neighbor"]
    rows = np.frombuffer(gates.read_bytes(), np.uint8).reshape(20, 3)
    a, b = 0, min(root[0])
    c = min(v for v in root[b] if v != a and v not in root[a])
    edges, clocks = {}, {}
    for station in (a, b, c):
        ports = {int(v) & 15 for v in rows[station]}
        clocks[station] = next(e for e in law.LABELLING if not ports.intersection(e))
        for slot, peer in enumerate(root[station]):
            gate = int(rows[station, slot])
            p, q = gate & 15, gate >> 4
            assert int(rows[peer, root[peer].index(station)]) == (p << 4 | q)
            edges[station, peer] = (p, q) if station < peer else (q, p)
    return (a, b, c), edges, clocks


def receiver(edge):
    p, q = edge
    turn = law.seam_unitary(law.seam_terms(GEN[p], GEN[q]), math.sqrt(2))
    x = np.diag([1.0, 0, 0, 0, 0, 0])
    y = np.diag([0.0, 1, 0, 0, 0, 0])
    probabilities = [float((1 - np.trace(rho @ x).real) / 2) for rho in (x, y)]
    assert probabilities == [0.0, 0.5]
    given_minus = 1 - law.probability(law.channel(law.kraus(turn), x), x)
    return float(np.clip(given_minus, 0.0, 1.0))


def capped_law(probs, clock_rate):
    law_k = np.array([1.0])
    for success in probs:
        if not success:
            return np.r_[np.zeros(LIMIT), 1.0]
        a = success / (success + 0.5 * clock_rate)
        law_k = np.convolve(law_k, a * (1 - a) ** np.arange(LIMIT))[:LIMIT]
    return np.r_[law_k, max(0.0, 1 - law_k.sum())]


def simulate(route, edges, reader, rng, *, arm="live", clock_rate=1):
    # Merge the independent Poisson clocks of the presently used link and the
    # local origin clock. All other disjoint appointments marginalize exactly.
    spin = np.array([receiver(edges[i, j]) for i, j in zip(route, route[1:])])
    pmark = 0.0 if arm in ("blank", "frozen_blank_booking") else 0.5
    live_spin = np.zeros_like(spin) if arm == "pinch" else spin
    probabilities = pmark * (live_spin if reader == "spin" else np.ones_like(spin))
    theory = capped_law(probabilities, clock_rate)
    stage = np.zeros(N, int)
    ticks = np.zeros(N, int)
    clock_visits = 0
    link_visits = 0
    sample = []
    idx = np.arange(N)
    while len(idx):
        is_clock = rng.random(len(idx)) < clock_rate / (1 + clock_rate)
        clocks, links = idx[is_clock], idx[~is_clock]
        negative = rng.random(len(clocks)) < 0.5
        ticks[clocks] += negative
        clock_visits += len(clocks)
        link_visits += len(links)
        booking = rng.random(len(links)) < pmark
        click = booking & (rng.random(len(links)) < live_spin[stage[links]])
        received = click if reader == "spin" else booking
        if len(clocks) and clocks[0] == 0:
            sample.append(["origin booking", int(negative[0])])
        elif len(links) and links[0] == 0:
            sample.append(
                [
                    "link",
                    int(stage[0]),
                    int(booking[0]),
                    int(click[0]),
                    int(received[0]),
                ]
            )
        stage[links] += received
        idx = idx[(stage[idx] < len(spin)) & (ticks[idx] < LIMIT)]
    hist = np.bincount(ticks, minlength=LIMIT + 1)
    cdf_gap = float(np.max(np.abs((hist / N - theory).cumsum())))
    return dict(
        route=route,
        reader=reader,
        arm=arm,
        clock_service_intensity=clock_rate,
        trials=N,
        origin_tick_limit=LIMIT,
        arrivals=int((stage == len(spin)).sum()),
        timeouts=int(hist[-1]),
        arrival_ticks_then_timeout=hist.tolist(),
        restricted_mean_ticks=float(ticks.mean()),
        predicted_restricted_mean=float(theory @ np.arange(LIMIT + 1)),
        max_cdf_error=cdf_gap,
        origin_clock_services=int(clock_visits),
        link_services=int(link_visits),
        per_hop_mark_probability=probabilities.tolist(),
        first_trial_local_ticks=int(ticks[0]),
        first_trial_events=sample,
    )


def spin_read(edge, ticks, sector, rng):
    unitary = law.seam_kraus(edge, math.sqrt(2))[sector]
    sl = slice(3 * sector, 3 * sector + 3)
    rot = unitary[sl, sl].real
    vec = Rotation.from_matrix(rot).as_rotvec()
    gamma = np.linalg.norm(vec)
    axis = vec / gamma
    u = E[np.argmin(np.abs(axis))]
    u = u - axis * (axis @ u)
    u = u / np.linalg.norm(u)
    v = np.cross(axis, u)

    def effects(direction):
        h = 1j * law.hat(direction)
        return ((h @ h - h) / 2, np.eye(3) - h @ h, (h @ h + h) / 2)

    rho = effects(u)[2]
    evolved = np.linalg.matrix_power(rot, ticks)
    rho = evolved @ rho @ evolved.T
    counts = []
    values = []
    for det in (u, v):
        probs = np.array([law.probability(rho, p) for p in effects(det)])
        bank = rng.multinomial(SPINS, np.maximum(probs, 0) / np.maximum(probs, 0).sum())
        counts.append(bank.tolist())
        values.append((bank[2] - bank[0]) / SPINS)
    measured = math.atan2(values[1], values[0])
    phase = measured + 2 * math.pi * round((ticks * gamma - measured) / (2 * math.pi))
    eps = math.sqrt(2 * math.log(2 * 12 / 0.01) / SPINS)
    rad = math.asin(math.sqrt(2) * eps) / gamma
    return dict(
        sector=sector,
        clock_edge=edge,
        local_minus_bookings=ticks,
        spin_counts=counts,
        one_turn_radians=gamma,
        spin_ticks=phase / gamma,
        simultaneous_radius_ticks=rad,
    )


def run():
    (a, b, c), edges, clocks = network()
    routes = {
        "AB": [a, b, a],
        "BA": [b, a, b],
        "BC": [b, c, b],
        "CB": [c, b, c],
        "AC": [a, b, c, b, a],
        "CA": [c, b, a, b, c],
    }
    seeds = np.random.SeedSequence(5192603).spawn(32)
    runs = {}
    num = 0
    for sensor in ("booking", "spin"):
        for key, route in routes.items():
            runs[sensor + "_" + key] = simulate(
                route, edges, sensor, np.random.default_rng(seeds[num])
            )
            num += 1
    for sensor, arm, rate in (
        ("booking", "blank", 1),
        ("spin", "blank", 1),
        ("booking", "frozen_blank_booking", 1),
        ("spin", "frozen_blank_booking", 1),
        ("booking", "pinch", 1),
        ("spin", "pinch", 1),
        ("booking", "live", 2),
        ("spin", "live", 2),
    ):
        runs[f"{sensor}_{arm}_{rate}"] = simulate(
            routes["AC"],
            edges,
            sensor,
            np.random.default_rng(seeds[num]),
            arm=arm,
            clock_rate=rate,
        )
        num += 1
    # DKW simultaneous probability for the entire set of independent echo panels.
    eps = math.sqrt(math.log(2 * len(runs) / 0.01) / (2 * N))
    predictions = {}
    for sensor in ("booking", "spin"):

        def hist(k):
            return np.array(runs[sensor + "_" + k]["arrival_ticks_then_timeout"]) / N

        single = np.convolve(hist("AB")[:-1], hist("BC")[:-1])[:LIMIT]
        for label in ("AC", "CA"):
            gap = float(max(abs(single.cumsum() - hist(label)[:-1].cumsum())))
            predictions[sensor + "_" + label] = dict(
                held_cdf_distance=gap, simultaneous_bound=3 * eps, passes=gap <= 3 * eps
            )
    readings = []
    for label in ("AC", "BA", "CA"):
        run = runs["booking_" + label]
        for sector in (0, 1):
            readings.append(
                spin_read(
                    clocks[run["route"][0]],
                    run["first_trial_local_ticks"],
                    sector,
                    np.random.default_rng(seeds[num]),
                )
            )
            num += 1
    return dict(
        stations=[a, b, c],
        clock_edges=clocks,
        canonical_gateway_ports=[edges[a, b], edges[b, c]],
        dkw_simultaneous_radius=eps,
        runs=runs,
        held_predictions=predictions,
        spin_check=readings,
        assumptions="Fresh-message apparatus, preparation resets and relay electronics; independent link service intensity one and independently serviced local clock. Clock records remove phase winding. Histograms include every scheduled trial.",
    )


if __name__ == "__main__":
    result("radar", run())
