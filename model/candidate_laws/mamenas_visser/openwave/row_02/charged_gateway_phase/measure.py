"""Follow the actual retained marked orbital to its gateway receiver."""

import argparse
from functools import cache
import gzip
from hashlib import sha256
import json
from math import log, sqrt

import numpy as np

from model.experiments.mamenas_visser_formation.reference import operators

from ...stock_transport.__main__ import receiver_frame
from ..charged_phase_transfer import measure as phase
from ..recoil_interference import measure as recoil
from .extract import HERE, held

BANK = 2**26
FAMILY = 2**16
SEEDS = (223621, 223627)
ARMS = ("retained", "location_first", "registered_gateway")
TOL = 2e-12
SIGNS = ("+", "-")


def material(cell, port, sector):
    source = recoil.sphere.clock.rest
    tape = source.sphere.steps(cell)
    turn, _ = source.material(tape, port, sector, sqrt(2))
    vector = turn[:, 0]
    np.testing.assert_allclose(vector.imag, 0, atol=TOL, rtol=0)
    np.testing.assert_allclose(np.vdot(vector, vector), 1, atol=TOL, rtol=0)
    return vector.real


def first_contact(u, v, host, theta, turns, prior_flag):
    clear, marked = turns
    left, right = np.zeros((6, 6), complex), np.zeros((6, 6), complex)
    left[3:, :3] = np.outer(u, host) / sqrt(2)
    right[:3, 3:] = theta * np.outer(host, v) / sqrt(2)
    inputs = (("left", left), ("right", right)) if prior_flag else (("unread", left + right),)
    for origin, wave in inputs:
        for sign in SIGNS:
            bit = 1 if sign == "+" else -1
            projected = (wave + bit * wave.T) / 2
            # Reversing the two complete input registers changes only the first sign's global factor.
            np.testing.assert_allclose((wave.T + bit * wave) / 2, bit * projected, atol=TOL, rtol=0)
            post = clear @ projected[:3, 3:] @ marked.T
            arrived = (clear @ host).conj() @ post
            np.testing.assert_allclose(np.vdot(arrived, arrived), np.vdot(post, post), atol=TOL, rtol=0)
            stayed = projected[3:, :3]
            yield origin, sign, arrived, float(np.vdot(stayed, stayed).real)


@cache
def endpoint_turns(edge, sign):
    clear, marked = operators(*edge, int(sign == "-"))
    return clear[:3, :3], marked[3:, 3:]


def move(mark, host, edge, sign, retained):
    """Full unlike-sector signed comparison before reading which endpoint holds the mark."""
    original = np.zeros((6, 6), complex)
    original[3:, :3] = np.outer(mark, host)
    bit = 1 if sign == "+" else -1
    post = (original + bit * original.T) / 2 if retained else original / sqrt(2)
    clear, rotated = endpoint_turns(edge, sign)
    full = clear @ post[:3, 3:] @ rotated.T
    arrived = (clear @ host).conj() @ full
    stayed = rotated @ post[3:, :3] @ clear.T
    np.testing.assert_allclose(arrived, bit * rotated @ mark / 2 if retained else 0, atol=TOL, rtol=0)
    return arrived, float(np.vdot(stayed, stayed).real)


def transport_branches(u, v, host, theta, first_edge, hops, arm):
    """Expose the actual far material to the booked terminal instrument."""
    first_turns = phase.book(first_edge)
    first_frame = receiver_frame(first_edge, "-")
    np.testing.assert_allclose(first_frame, first_turns[1], atol=TOL, rtol=0)
    for origin, first_sign, arrived, stayed in first_contact(
            u, v, host, theta, first_turns, arm == "location_first"):
        yield (origin, first_sign, "", "first_stay"), stayed, None, None
        branches = [("", arrived, first_frame)]
        for i, (edge, blank) in enumerate(hops):
            final = i == len(hops) - 1
            following = []
            for tape, mark, frame in branches:
                for sign in SIGNS:
                    path = tape + sign
                    retained = not (final and arm == "registered_gateway")
                    transferred, mass = move(mark, blank, edge, sign, retained)
                    if not retained:
                        yield (origin, first_sign, path, "gateway_stay"), mass, None, None
                        continue
                    yield (origin, first_sign, path, f"stay_{i}"), mass, None, None
                    transported = receiver_frame(edge, sign)
                    np.testing.assert_allclose(transported, endpoint_turns(edge, sign)[1], atol=TOL, rtol=0)
                    updated_frame = transported @ frame
                    if final:
                        yield (origin, first_sign, path, "arrival"), 0., transferred, updated_frame
                    else:
                        following.append((path, transferred, updated_frame))
            branches = following


def law(u, v, host, theta, first_edge, axes, hops, arm):
    events = []
    for history, missed, arrived, frame in transport_branches(u, v, host, theta, first_edge, hops, arm):
        if arrived is None:
            events.append((history, [0., 0., 0., missed]))
        else:
            clicks = abs((frame @ axes).conj().T @ arrived)**2
            events.append((history, [*clicks, 0.]))
    history, weights = zip(*events, strict=True)
    matrix = np.array(weights)
    assert len(set(history)) == len(history)
    np.testing.assert_allclose(matrix.sum(), 1, atol=TOL, rtol=0)
    return history, matrix


def terminal_read(table, history):
    arrivals = [(1 if first == "+" else -1, table[i])
                for i, (_, first, _, outcome) in enumerate(history) if outcome == "arrival"]
    n = sum(int(row.sum()) for _, row in arrivals)
    y = sum(sign * (int(row[0]) - int(row[1])) for sign, row in arrivals)
    return n, y / n if n else None


def erased_first_sign(table, history):
    collapsed = {}
    for record, row in zip(history, table, strict=True):
        origin, _, tape, outcome = record
        key = (origin, tape, outcome)
        collapsed[key] = collapsed.get(key, 0) + row
    return np.array(list(collapsed.values()))


def route_setup(donor, route):
    _, ring, stock = phase.recovered(donor)
    first_edge = tuple(sorted(ring[:2]))
    u, host = stock[0][3:], stock[1][:3]
    v, axes, component = phase.frame(u, phase.book(first_edge)[1])
    gate = route["gates"][route["selected_slot"]]
    local = gate["local_path"]
    hops = [(tuple(sorted((a, b))), material(donor, b, 0)) for a, b in zip(local, local[1:])]
    cross_edge = (gate["port"], gate["peer_port"])
    if donor["cell"] > gate["peer_cell"]:
        cross_edge = cross_edge[::-1]
    remote = route["peer_excerpt"]
    assert remote["cell"] == gate["peer_cell"]
    assert recoil.sphere.clock.rest.sphere.first_word(remote)[gate["peer_port"]] == 0
    hops.append((cross_edge, material(remote, gate["peer_port"], 0)))
    return u, v, host, component, first_edge, axes, hops, gate


def compare(donor, route, earlier, rngs):
    u, v, host, component, first_edge, axes, hops, gate = route_setup(donor, route)
    p_far = 2.**(-1 - len(hops))
    arms = {}
    for arm in ARMS:
        history, positive = law(u, v, host, 1j, first_edge, axes, hops, arm)
        negative_history, negative = law(u, v, host, -1j, first_edge, axes, hops, arm)
        assert history == negative_history
        np.testing.assert_allclose(positive.sum(axis=1), negative.sum(axis=1), atol=TOL, rtol=0)
        np.testing.assert_allclose(erased_first_sign(positive, history), erased_first_sign(negative, history),
                                   atol=TOL, rtol=0)
        mask = np.array([outcome == "arrival" for _, _, _, outcome in history])
        np.testing.assert_allclose(positive[mask].sum(), 0 if arm == "registered_gateway" else p_far, atol=TOL, rtol=0)
        if arm == "retained":
            score = np.array([1 if first == "+" else -1 for _, first, _, _ in history])
            means = [score[mask] @ (table[mask, 0] - table[mask, 1]) / p_far for table in (positive, negative)]
            np.testing.assert_allclose(means, [sqrt(component), -sqrt(component)], atol=TOL, rtol=0)
        else:
            np.testing.assert_allclose(positive, negative, atol=TOL, rtol=0)

        labs = []
        for rng, reference in zip(rngs, earlier["calibration"], strict=True):
            banks = [phase.bank(rng, table, BANK) for table in (positive, negative)]
            readings = [terminal_read(tape, history) for tape in banks]
            radius = [sqrt(2 * log(2 * FAMILY / .01) / n) if n else None for n, _ in readings]
            target = sqrt(component) if arm == "retained" else 0.
            old_weight = reference["ray_perpendicular"][1] / phase.BANK
            interval = (sqrt(max(0., old_weight - phase.RADIUS / 2)),
                        sqrt(min(1., old_weight + phase.RADIUS / 2)))
            for (n, value), error, polarity in zip(readings, radius, (1, -1), strict=True):
                if arm == "registered_gateway":
                    assert n == 0
                else:
                    assert n and abs(value * polarity - target) < error
                    if arm == "retained":
                        assert interval[0] - error <= polarity * value <= interval[1] + error
            labs.append({"counts": [tape.tolist() for tape in banks], "far_reads": readings, "radius_99": radius})
        arms[arm] = {"history": history, "stations": labs}
    return {"route": gate["local_path"], "gate_sites": [gate["port"], gate["peer_port"]],
            "peer_cell": gate["peer_cell"], "far_probability": p_far, "arms": arms}


def run():
    source = gzip.decompress((phase.DONOR_PACKAGE / "sources.json.gz").read_bytes())
    routes = (HERE / "gateway_sources.json.gz").read_bytes()
    prior = (phase.HERE / "records.json.gz").read_bytes()
    assert sha256(source).hexdigest() == phase.EXCERPT
    donors = {tuple(row["origin"]): row for row in json.loads(gzip.decompress(prior))["donors"]}
    selected = {tuple(row["source"]): row for row in json.loads(gzip.decompress(routes))["routes"]}
    result = []
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    n_resolved = 0
    minimum = 1.
    largest_position_difference = 0.
    depths = {}
    for level, windows in json.loads(source)["levels"].items():
        for window in windows:
            for donor in window["donors"]:
                port = recoil.sphere.clock.rest.sphere.first_word(donor).index(1)
                key = (level, donor["cell"], port)
                route = selected[key]
                if route["selected_slot"] is None:
                    result.append({"source": key, "protocol_refusal": "no_clear_peer"})
                    continue
                run_data = compare(donor, route, donors[key], rngs)
                result.append({"source": key, **run_data})
                hops = len(run_data["route"]) + 1
                depths[hops] = depths.get(hops, 0) + 1
                lower = []
                for station in run_data["arms"]["retained"]["stations"]:
                    (a, y), (b, z) = station["far_reads"]
                    low, high = station["radius_99"]
                    lower.extend((y - low, -z - high))
                    largest_position_difference = max(largest_position_difference, abs(a-b)/BANK)
                minimum = min(minimum, *lower)
                n_resolved += min(lower) > 0
    assert 2 * len(result) * len(ARMS) * 2 <= FAMILY
    return {"routes_sha256": sha256(routes).hexdigest(), "first_comparison_sha256": sha256(prior).hexdigest(),
            "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(), "seeds": SEEDS, "bank": BANK,
            "summary": {"protocol_refusals": sum("protocol_refusal" in row for row in result),
                        "hops_to_peer_counts": depths, "resolved_donors": n_resolved,
                        "smallest_phase_lower_99": round(minimum, 12),
                        "max_far_frequency_difference": round(largest_position_difference, 12)},
            "donors": result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    raw = held.encoded(result)
    path = HERE / "records.json.gz"
    if args.write:
        with path.open("xb") as archive:
            archive.write(gzip.compress(raw, mtime=0))
    elif gzip.decompress(path.read_bytes()) != raw:
        raise SystemExit("Gateway detector records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
