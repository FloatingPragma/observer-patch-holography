"""Test a stationary, neutral electric source on the complete incident face registry."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
import json
from math import gcd, lcm
from pathlib import Path
import subprocess

import networkx as nx
import sympy as sp

from ....electric import CHARGE_THIRDS, ElectricField, swap_term
from ...receipts import matches
from ...row_27.optical_transfer.native import DEFAULT_COLLIDER, load_inputs
from ...row_20.route_memory import aperture, around, bare_rim, edge
from ..guard_reconstruction.joint_exterior import neighbourhood
from ..guard_reconstruction.sphere_transfer import (
    DEFAULT,
    MANIFESTS,
    SMALL,
    mounted_rows,
    require,
    services,
    small_rows,
)

HERE = Path(__file__).resolve().parent
H = Q(1, 3)
LAST = 8
GUARD = 1597173357


def registry(row, at):
    @cache
    def face(a, b):
        start = (a, b)
        ring = []
        for _ in range(6):
            ring.append(a)
            peers = row(b)[0]
            a, b = b, peers[(peers.index(a) + 1) % 3]
            if (a, b) == start:
                k = ring.index(min(ring))
                return tuple(ring[k:] + ring[:k])
        raise ValueError("Missing physical face")

    @cache
    def live(f):
        return all(v in at(u) for u, v in around(f))

    def incident(seams):
        return {
            f for a, b in seams for u, v in ((a, b), (b, a)) if live(f := face(u, v))
        }

    return incident


def rim_word(rim):
    return {edge(u, v): 1 if u < v else -1 for u, v in around(rim)}


def signed_curl(field, f):
    return sum(sign * field.get(e, 0) for e, sign in rim_word(f).items())


def spectrum(at, incident, hub, stop):
    ranks = []
    for radius in range(stop + 1):
        scope = neighbourhood(hub, at, radius)
        g = nx.Graph()
        g.add_nodes_from(sorted(scope))
        g.add_edges_from(
            sorted({edge(a, b) for a in scope for b in at(a) if b in scope})
        )
        cycles = list(map(rim_word, nx.cycle_basis(g)))
        seams = sorted(edge(a, b) for a, b in g.edges)
        faces = sorted(incident(seams))
        matrix = (
            sp.Matrix(
                [[signed_curl(column, face) for column in cycles] for face in faces]
            )
            if faces and cycles
            else sp.zeros(len(faces), len(cycles))
        )
        kernel = matrix.nullspace()
        ranks.append(
            dict(
                hops=radius,
                owners=len(scope),
                seams=len(seams),
                cycles=len(cycles),
                incident_faces=len(faces),
                static_dimension=len(kernel),
            )
        )
        if kernel:
            require(
                len(kernel) == 1, "Minimal ball has more than one stationary direction"
            )
            vector = kernel[0]
            flow = {
                e: sum(Q(w) * c.get(e, 0) for w, c in zip(vector, cycles, strict=True))
                for e in seams
            }
            flow = {e: v for e, v in flow.items() if v}
            power = 3 / max(map(abs, flow.values()))
            # Choose a reproducible sign; all comparisons retain both signs.
            power *= 1 if next(iter(flow.values())) > 0 else -1
            return ranks, {e: power * p for e, p in flow.items()}, g
    raise ValueError("No stationary direction in the registered search window")


def field_norm(field):
    return sum((Q(z) ** 2 / 2 for z in field.values()), Q(0))


def acquire(at, incident, hub, stop, collider):
    ranks, source, g = spectrum(at, incident, hub, stop)
    overlaps = sorted(incident(source))
    covered = set().union(*(rim_word(f) for f in overlaps), source)
    storage = field_norm(source)
    require(
        storage > 0 and all(signed_curl(source, f) == 0 for f in overlaps),
        "The candidate storage has incident curl",
    )

    # Use the first ordered pair of active faces that share one seam and lie
    # outside the source support. Distance selects a nearby pair, not a shape.
    exterior = [
        f for f in sorted(incident(g.edges)) if not rim_word(f).keys() & source.keys()
    ]
    pairs = [
        (a, b)
        for a in exterior
        for b in exterior
        if a != b and len(rim_word(a).keys() & rim_word(b).keys()) == 1
    ]
    require(pairs, "No neighbouring exterior pulse heads")
    distance = nx.single_source_shortest_path_length(g, hub)

    def score(pair):
        return (min(distance.get(x, stop + 1) for x in pair[0]), pair)

    emitter, reflector = min(pairs, key=score)
    launch_seam = min(rim_word(emitter).keys() - rim_word(reflector).keys())
    remote_seam = min(rim_word(reflector).keys() - rim_word(emitter).keys())
    faces = {emitter, reflector, *overlaps}
    # A kick cannot travel more than one face hop per update. Include a halo
    # from the launch so its boundary cannot affect this finite signal.
    pulse_faces = {emitter}
    for _ in range(LAST + 1):
        pulse_faces |= incident(set().union(*(rim_word(f) for f in pulse_faces)))
    active = sorted(faces | pulse_faces)
    edges = sorted(covered | set().union(*(rim_word(f) for f in active)))

    def trace(gain, launch, closed):
        initial = defaultdict(Q, {e: gain * n for e, n in source.items()})
        if launch:
            for e, direction in rim_word(emitter).items():
                initial[e] += direction
        field = ElectricField(
            edges, initial, faces=[f for f in active if not closed or f != reflector]
        )
        require(all(n == 0 for n in field.divergence().values()), "Invented charge")
        results = []
        for tick in range(LAST + 1):
            results.append(
                (
                    tuple(Q(field.read(*e)) for e in edges),
                    tuple(field._magnetic.get(f, Q(0)) for f in active),
                )
            )
            if tick != LAST:
                field.step(H)
        return results

    zero = trace(0, False, False)
    live = trace(0, True, False)
    shutter = trace(0, True, True)
    reference = tuple(source.get(e, Q(0)) for e in edges)
    for gain in (-1, 1, 2):
        for baseline, launched, blocked in (
            (zero, False, False),
            (live, True, False),
            (shutter, True, True),
        ):
            held = trace(gain, launched, blocked)
            require(
                all(
                    bmag == hmag
                    and all(
                        h - b == gain * d
                        for h, b, d in zip(helf, belf, reference, strict=True)
                    )
                    for (helf, hmag), (belf, bmag) in zip(held, baseline, strict=True)
                ),
                "A source-dependent exterior field was detected",
            )
            if not launched:
                require(
                    all(
                        field_norm(dict(zip(edges, e, strict=True)))
                        == gain**2 * storage
                        for e, _ in held
                    ),
                    "Static source energy changed",
                )

    i, j = map(edges.index, (launch_seam, remote_seam))
    outside = [
        [str(e[i]), str(e[j]), str(e[i] - q[i])]
        for (e, _), (q, _) in zip(live, shutter, strict=True)
    ]
    require(
        any(Q(x[1]) for x in outside) and any(Q(x[2]) for x in outside),
        "Outside observers cannot discriminate the pulse or reflector control",
    )
    native, _, _ = load_inputs()
    job = dict(
        edges=edges,
        active=active,
        emitter=emitter,
        reflector=reflector,
        source=[[a, b, str(x)] for (a, b), x in source.items()],
        outside=[launch_seam, remote_seam],
        last=LAST,
        trace=outside,
        reader_sha256=native["reader_sha256"],
    )
    js = subprocess.check_output(
        ["node", str(HERE / "collider.mjs"), str(collider)],
        input=json.dumps(job).encode(),
    )
    dual = json.loads(js)
    require(dual["trace"] == outside, "Collider and Python pulse traces differ")
    denominator = lcm(*(z.denominator for z in source.values()))
    integer = [int(z * denominator) for z in source.values()]
    step = gcd(*integer)
    primitive = [v // step for v in integer]
    projection = sum(
        value * v for value, v in zip(source.values(), primitive, strict=True)
    )
    return dict(
        centre=hub,
        search=ranks,
        supported_seams=[[a, b, str(x)] for (a, b), x in source.items()],
        incident_faces=overlaps,
        field_energy_at_unit_switch=str(storage),
        field_energy_decimal=round(float(storage), 10),
        tested_loads=[-1, 0, 1, 2],
        collider_reader_sha256=dual["reader_sha256"],
        projected_charge_score=str(projection),
        primitive_integer_max=max(map(abs, primitive)),
        primitive_integer_energy=str(Q(sum(v * v for v in primitive), 2)),
        full_readings_checked=9 * (LAST + 1) * (len(edges) + len(active)),
        launch_face=emitter,
        reflector_face=reflector,
        launch_head=launch_seam,
        exterior_receiver=remote_seam,
        exterior_trace=outside,
    )


def closed_small_tour(source_records, owners, at, incident):
    field = {(a, b): Q(word) for a, b, word in source_records["supported_seams"]}
    ring_graph = nx.Graph(list(field))
    require(
        all(d == 2 for _, d in ring_graph.degree), "Small support is not a simple rim"
    )
    (raw,) = nx.cycle_basis(ring_graph)
    whole = sorted({edge(a, b) for a in owners for b in at(a)})
    faces = sorted(incident(whole))
    outside = nx.Graph()
    outside.add_nodes_from(owners)
    outside.add_edges_from(e for e in whole if e not in field)
    for home in sorted(raw):
        paths = nx.single_source_shortest_path(outside, home)
        donors = sorted(set(paths) - set(raw), key=lambda a: (len(paths[a]), a))[:3]
        if len(donors) == 3:
            break
    else:
        raise ValueError("No off-rim charge reservoir on the native sphere")
    background = defaultdict(Q)
    for donor in donors:
        path = paths[donor][::-1]
        for u, v in zip(path, path[1:]):
            background[edge(u, v)] += 1 if u < v else -1
    edges = sorted(set(field) | set(background))
    stocks = (
        {u: 4 for a, b in edges for u in (a, b)} | {u: 1 for u in donors} | {home: 5}
    )

    def perform(pointer, config, tours):
        for a, b in tours:
            t = swap_term(config[a], config[b], pointer.read(a, b))
            pointer.apply_term(a, b, t)
            config[a], config[b] = t.left, t.right

    i = raw.index(home)
    ring = raw[i:] + raw[:i]
    trials = []
    for path in (ring, ring[:1] + ring[:0:-1]):
        arm, config = ElectricField(edges, background), stocks.copy()
        require(
            all(
                arm.divergence().get(u, 0) == CHARGE_THIRDS[s]
                for u, s in config.items()
            ),
            "Small tour charge preparation disagrees with Gauss",
        )
        swaps = around(path)
        perform(arm, config, swaps)
        delta = {e: arm.read(*e) - background[e] for e in edges}
        require(
            config == stocks
            and all(abs(v) == abs(field.get(e, 0)) for e, v in delta.items())
            and all(
                signed_curl(delta, f) == 0 for f in source_records["incident_faces"]
            ),
            "Closed tour did not write the measured harmonic magnitude",
        )
        work = field_norm({e: arm.read(*e) for e in edges}) - field_norm(background)
        require(
            work == Q(source_records["field_energy_at_unit_switch"]),
            "Closed tour work disagrees with measured storage",
        )
        period = sum(arm.read(*e) for e in around(ring))
        perform(arm, config, reversed(swaps))
        require(
            config == stocks and all(arm.read(*e) == background[e] for e in edges),
            "Closed preparation has no exact inverse",
        )
        before = ElectricField(whole, background, faces=faces)
        after = ElectricField(
            whole,
            {e: background.get(e, Q(0)) + delta.get(e, Q(0)) for e in whole},
            faces=faces,
        )
        exterior = set(whole) - field.keys()
        for _ in range(LAST + 1):
            require(
                all(before.read(*e) == after.read(*e) for e in exterior)
                and before._magnetic == after._magnetic
                and sum((after.read(*e) ** 2 - before.read(*e) ** 2) / 2 for e in whole)
                == work,
                "Closed preparation changes the exterior on the complete sphere",
            )
            before.step(H)
            after.step(H)
        trials.append(
            dict(
                rim_path=path,
                signed_period=str(period),
                net_work=str(work),
                exterior_seams_checked=len(exterior),
                magnetic_faces_checked=len(faces),
                matched_appointments=LAST + 1,
            )
        )
    return dict(home=home, balancing_owners=donors, trials=trials)


def placed_camera_loop(row, at, incident):
    camera = aperture()
    ring, _ = bare_rim(camera)
    source = {e: 3 * n for e, n in rim_word(ring).items()}
    require(all(b in at(a) for a, b in source), "Camera seam no longer enrolled")
    faces = sorted(incident(source))
    chart = sorted(set(source).union(*(rim_word(f) for f in faces)))
    native = ElectricField(chart, source, faces=faces)
    native.step(H)
    live = [(f, str(native._magnetic[f])) for f in faces if native._magnetic[f]]
    require(live, "The ten-seam camera source also survives with full incidence")
    digest = sha256(
        b"".join(
            int(u).to_bytes(8, "little") + row(u)[1].tobytes()
            for u in sorted(set().union(*(set(f) for f in faces), set(ring)))
        )
    )
    return dict(
        ring=ring,
        held_camera_energy=str(field_norm(source)),
        archived_incident_faces=faces,
        nonzero_first_native_kicks=live,
        native_rows_sha256=digest.hexdigest(),
    )


def experiment(archive, collider):
    owners, small = small_rows(archive, "level2")
    small_at = services(small)
    small_incidence = registry(small, small_at)
    little = acquire(small_at, small_incidence, 128, 4, collider)
    cuts = []
    for cut in (3000, 7904):
        row = mounted_rows(archive, cut)
        at = services(row)
        incident = registry(row, at)
        cuts.append(acquire(at, incident, GUARD, 11, collider))
    require(cuts[0] == cuts[1], "The two cuts reproduce different source contrasts")
    require(
        Q(cuts[0]["projected_charge_score"]).denominator > 1,
        "The chosen Level 202 amplitude does not test the integer preparation invariant",
    )
    return dict(
        release="20261203-electric-seams-v1",
        manifests={"level2": SMALL["level2"], **MANIFESTS},
        whole_small_sphere=little,
        small_closed_work=closed_small_tour(little, owners, small_at, small_incidence),
        level202=cuts[0],
        ten_seam_camera_check=placed_camera_loop(row, at, incident),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=DEFAULT)
    parser.add_argument("--collider", type=Path, default=DEFAULT_COLLIDER)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = experiment(args.archive, args.collider)
    path = HERE / "receipt.json"
    if args.write:
        path.write_text(json.dumps(receipt, indent=2) + "\n")
    else:
        require(matches(path, receipt), "Different stationary-source observer readings")
    for key in ("whole_small_sphere", "level202"):
        p = receipt[key]
        print(
            key,
            p["search"][-1],
            "storage",
            p["field_energy_decimal"],
            "exterior exact comparisons",
            p["full_readings_checked"],
        )
