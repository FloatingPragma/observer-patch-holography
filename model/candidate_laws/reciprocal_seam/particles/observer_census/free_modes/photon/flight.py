"""Which observer clock comparison dates a controllable signal?"""

from fractions import Fraction as Q
import json
from math import exp, cosh, cos, sin

import networkx as nx
import numpy as np
from direction import (
    load_chart,
    SOURCE,
    prepare_arms,
    first_front,
    signed_incidence,
    edge,
    sides,
    winding,
    field,
    launch,
    hashlib,
    need,
    H,
    ACTION,
    APERTURE_SHA256,
    swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_29.wave_clock import (
    commission_hand,
    read_hand,
)

TARGETS = (75, 72, 69, 70, 66, 7, 5)
STEPS = 8
SEED = 2026121267


def ranging(graph, starts, rim, rng):
    # The receiving station launches and recovers its tag, so both dates use one hand.
    d, s, r = min(
        (nx.shortest_path_length(graph, x, y), x, y) for x in starts for y in rim
    )
    path = nx.shortest_path(graph, r, s)
    route = path + path[-2::-1]
    stock = dict.fromkeys(path, 0)
    stock[r] = 4
    for t, (a, b) in enumerate(zip(route, route[1:]), 1):
        move = swap_term(stock[a], stock[b])
        need(move.flux == 0 and (move.left, move.right) == (0, 4), "Neutral path")
        stock[a], stock[b] = move.left, move.right
        need((stock[r] == 4) == (t == 2 * d), "First return")
    hand = commission_hand(r, 2 * d, 1, 0.3, rng)
    read = read_hand(hand, 2 * d)
    need(Q(read["reference_intervals"]) == 2 * d, "Marker reading")
    return dict(stations=route, round_trip=read, range=d)


def main():
    camera, edges, faces, source = load_chart()
    raw = (field.MOUNT / camera["run"] / "manifest.json").read_bytes()
    need(
        hashlib.sha256(raw).hexdigest() == camera["manifest_sha256"]
        and json.loads(raw)["release"] == field.RELEASE,
        "Manifest",
    )
    (birth,) = [g for g in camera["gateways"] if tuple(g[:2]) == SOURCE]
    arms, info = prepare_arms(edges, faces, birth, source)
    graph = nx.Graph(edges)
    ids = sorted(first_front(faces, source))
    inc = signed_incidence(faces)
    dual = nx.Graph()
    for items in inc.values():
        if len(items) == 2:
            dual.add_edge(items[0][0], items[1][0])
    contacts = [e for e in edges if any(i in ids for i, _ in inc.get(e, []))]
    C = np.zeros((len(contacts), len(ids)), dtype=int)
    for j, e in enumerate(contacts):
        for i, s in inc[e]:
            C[j, ids.index(i)] = s
    opening = np.array([int(arms[0].read(*e)) for e in contacts])
    J = 3 * C[:, ids.index(source)]
    need(
        np.array_equal(J, [arms[1].read(*e) - arms[0].read(*e) for e in contacts]),
        "Launch",
    )
    engine, bank = launch(
        field.COLLIDER,
        contacts,
        [faces[i] for i in ids],
        opening,
        dict(park=J * 0, forward=J, reverse=-J),
        STEPS,
    )
    delta = bank["forward"] - bank["park"]
    need(np.array_equal(delta, bank["park"] - bank["reverse"]), "Source control")
    k, V = np.linalg.eigh(C.T @ C)
    nu = np.sqrt(k - k * k / 36)
    alpha = (nu - 1j * H * k / 2) / np.sqrt(2 * ACTION * nu)
    z = 3 * V[ids.index(source)] * alpha
    v = exp(-2 * np.vdot(z, z).real)
    rng = np.random.default_rng(SEED)
    word = (1, 2, 3, 4, 5, 0)
    observations = []
    for f in TARGETS:
        rim = faces[f]
        need(
            set(rim).isdisjoint(info["positive_route"] + list(info["compensators"])),
            "Overlap",
        )
        home = ranging(graph, [SOURCE[0]], rim, rng)
        loops = ranging(graph, faces[source], rim, rng)
        need(home["stations"][0] == loops["stations"][0], "Different clock owner")
        station = home["stations"][0]
        hand = commission_hand(station, STEPS, 2, 0.4, rng)
        sender = commission_hand(SOURCE[0], STEPS, 1, 0.2, rng)
        shift = winding(word, 4)
        beta = shift * V[ids.index(f)] * alpha
        gain = exp(-np.vdot(beta, beta).real / 2)
        B = Q()
        records = []
        for t in range(STEPS + 1):
            d = z * np.exp(-2j * t * np.arcsin(np.sqrt(k) / 6))
            r, phi = 2 * np.vdot(d, beta).real, 2 * np.vdot(d, beta).imag
            phase = -shift * B / ACTION
            need(abs(float(phase) - phi) < 1e-12, "Meter prediction")
            phi = float(phase)
            odd = gain * (cos(phi) - v * cosh(r)) / (1 - v)
            even = gain * (cos(phi) + v * cosh(r)) / (1 + v)
            averaged = ((1 - v) * odd + (1 + v) * even) / 2
            need(abs(averaged - gain * cos(phi)) < 1e-12, "Ignoring source sign")
            records.append(
                dict(
                    phase=str(phase),
                    signed=gain * sin(phi),
                    park=gain,
                    dark=odd,
                    bright=even,
                    ignored=averaged,
                )
            )
            B -= Q(int(C[:, ids.index(f)] @ delta[t]), 3 * 9**t)
        first = next(t for t, y in enumerate(records) if Q(y["phase"]))
        front, expected = first_front(faces, source)[f]
        need(
            first == front and Q(records[first]["phase"]) == -shift * expected / ACTION,
            "Front",
        )
        arrival = read_hand(hand, first)
        checkpoint = read_hand(sender, first)
        need(
            Q(arrival["reference_intervals"])
            == Q(checkpoint["reference_intervals"])
            == first,
            "Clock",
        )
        at_floor = next(
            (t for t, y in enumerate(records) if abs(y["signed"]) >= 0.0001), None
        )
        if f == 75:
            need(
                0 < abs(records[0]["dark"] - gain) < 1e-5
                and not Q(records[0]["phase"]),
                "Conditional correlation",
            )
        # Check why equal ranges differ, without discarding any enrolled marker shortcut.
        path = loops["stations"][: loops["range"] + 1]
        need(
            len(list(nx.all_shortest_paths(graph, path[0], path[-1]))) == 1,
            "Ambiguous route",
        )
        shared = []
        for a, b, c in zip(path[::2], path[1::2], path[2::2]):
            left = {i for i, _ in inc[edge(a, b)]}
            right = {i for i, _ in inc[edge(b, c)]}
            shared.append(sorted(left & right))
        dual_path = nx.shortest_path(dual, source, f)
        need(
            len(dual_path) - 1 == first and first == 1 + len(shared) + shared.count([]),
            "Comparison geometry",
        )
        observations.append(
            dict(
                face=f,
                common_faces=shared,
                relay=dual_path,
                home=home,
                rims=loops,
                sender=checkpoint,
                receiver=arrival,
                ideal=first,
                floor=at_floor,
                values=records,
            )
        )
    fits = {}
    for choice in ("home", "rims"):
        ranges = [
            Q(y[choice]["round_trip"]["reference_intervals"]) / 2 for y in observations
        ]
        times = [Q(y["receiver"]["reference_intervals"]) for y in observations]
        slope = (times[1] - times[0]) / (ranges[1] - ranges[0])
        offset = times[0] - slope * ranges[0]
        errors = [t - (offset + slope * r) for t, r in zip(times, ranges)]
        need(not any(errors[:4]) and all(errors[4:]), "Directional check")
        fits[choice] = dict(
            slope=str(slope), offset=str(offset), residuals=list(map(str, errors))
        )
    print(
        json.dumps(
            dict(
                run=camera["run"],
                release=field.RELEASE,
                manifest_sha256=camera["manifest_sha256"],
                engine_sha256=engine,
                camera_sha256=APERTURE_SHA256,
                seed=SEED,
                fits=fits,
                observations=observations,
            ),
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
