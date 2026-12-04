"""Recover clocks, mouths and the smallest connected face cover of this registered birth source."""

from collections import deque
from functools import cache
from hashlib import sha256
from itertools import combinations
import networkx as nx
import sympy as sym
import json
from struct import unpack_from

import numpy as np

from ...row_19.late_collar_readout import HOME
from ...row_29.finite_pulse import edge, sides
from ..rim_capacity.acquire import (
    GUARD,
    PRIVATE,
    OUTSIDE,
    MANIFESTS,
    SHARED,
    BIRTHS,
    agreement_book,
    coarse_rule,
    enrolled_graph,
    mounted_rows,
    require,
)
from ..rim_capacity.crossings import central_readings

ROOT = (1597173349, 1597173357)
REMOTE = 1597173351


def widened(centre, remote, base, adjacent, owners, neighbours):
    graph = nx.Graph()
    graph.add_node(centre)
    front = {centre}
    counts = []
    for depth in range(1, 5):
        discovered = set()
        for f in front:
            for g in adjacent(f):
                if g not in graph:
                    discovered.add(g)
                graph.add_edge(f, g)
        front = discovered
        dist = dict(nx.all_pairs_shortest_path_length(graph))
        candidates = []
        legal = []
        for f in sorted(graph):
            private = {edge(*s) for s in sides(f)} - {
                edge(*s) for g in graph if g != f for s in sides(g)
            }
            if any(
                a not in owners
                and any(b not in f and b not in owners for b in neighbours(a).values())
                for e in private
                for a in e
            ):
                legal.append(f)
        for three in combinations([f for f in legal if f != centre], 3):
            G = sym.Matrix(
                [
                    [
                        (dist[centre][a] ** 2 + dist[centre][b] ** 2 - dist[a][b] ** 2)
                        for a in three
                    ]
                    for b in three
                ]
            )
            if G[:2, :2].det() > 0 and G.det() > 0:
                candidates.append((int(G.det()), three))
        counts.append(
            dict(
                face_radius=depth,
                faces=len(graph),
                tested_quartets=len(
                    list(combinations([f for f in legal if f != centre], 3))
                ),
                positive_quartets=len(candidates),
            )
        )
        if candidates:
            det, t = min(candidates, key=lambda d: (-d[0], d[1]))
            active = (*base, *sorted(set(graph) - set(base)))
            return (
                active,
                [centre, *t, remote],
                dict(search=counts, selected_twice_gram_determinant=det),
            )
    raise ValueError("No bounded nonsingular quartet")


def acquisition(archive, radius, *, wide=False):
    run = f"level202-r{radius}"
    row = mounted_rows(archive, radius)
    neighbours = enrolled_graph(row)
    owners, words, _, _ = agreement_book(row, coarse_rule())

    @cache
    def face(a, b):
        start = (a, b)
        ring = []
        for _ in range(6):
            ring.append(a)
            links = row(b)[0]
            a, b = b, links[(links.index(a) + 1) % 3]
            if (a, b) == start:
                break
        require(
            (a, b) == start and len(set(ring)) == len(ring) in (5, 6),
            "Unclosed physical face",
        )
        k = ring.index(min(ring))
        return tuple(ring[k:] + ring[:k])

    def enrolled(ring):
        return all(b in neighbours(a).values() for a, b in sides(ring))

    def adjacent(f):
        return sorted({other for a, b in sides(f) if enrolled(other := face(b, a))})

    centre = face(*ROOT)

    def paths_to(tag):
        # Search by number of neighboring enrolled faces. Stop after every
        # shortest arrival, so equal-length paths and outside coverage can be compared.
        queue = deque([(centre,)])
        distances = {centre: 0}
        reached = []
        while queue:
            path = queue.popleft()
            if reached and len(path) > len(reached[0]):
                break
            if tag in path[-1]:
                reached.append(path)
                continue
            require(len(path) <= 10, "Outside bounded face-search aperture")
            for f in adjacent(path[-1]):
                if f not in distances or distances[f] == len(path):
                    distances[f] = len(path)
                    queue.append((*path, f))
        require(reached, "No enrolled face route")
        return reached

    need = set(owners) | set(OUTSIDE)
    shortest = paths_to(REMOTE)
    choices = [p for p in shortest if need <= set().union(*p)]
    if choices:
        chosen = min(choices)
        active = chosen
    else:
        chosen = min(shortest)
        wings = [f for f in adjacent(centre) if need <= set().union(*chosen, f)]
        require(wings, "Face route misses more than one required receiver")
        active = (*chosen, min(wings))
    require(all(enrolled(f) for f in active), "Unenrolled corridor")
    centres = [centre, chosen[len(chosen) // 2], chosen[-1]]
    if len(active) > len(chosen):
        centres.append(active[-1])
    design = {}
    if wide:
        active, centres, design = widened(
            centre, chosen[-1], active, adjacent, owners, neighbours
        )
    incident = {a: [i for i, f in enumerate(active) if a in f] for a in sorted(need)}
    require(all(incident.values()), "Lost source station")
    installations = []
    for f in centres:
        candidates = sorted(
            (a, b)
            for a in f
            if a not in owners
            for b in neighbours(a).values()
            if b not in f and b not in owners
        )
        candidates = [
            (a, b)
            for a, b in candidates
            if not set((a, b)) & {v for inst in installations for v in inst[:2]}
        ]
        require(candidates, "No independent launch pair")
        a, b = candidates[0]
        private_edges = [
            edge(y, z)
            for y, z in sides(f)
            if not any(y in g and z in g for g in active if g != f)
        ]
        local = [e for e in private_edges if a in e]
        if not local:
            a, b = next(
                (y, z) for y, z in candidates if any(y in e for e in private_edges)
            )
            local = [e for e in private_edges if a in e]
        installations.append((a, b, min(local)))
    visited = set().union(*active) | {b for a, b, e in installations} | {HOME}
    manifest = json.loads((archive / run / "manifest.json").read_text())
    folder = archive / run / "material"
    n = manifest["owners"]

    def mapped(name, dt, shape):
        f = folder / name
        require(
            f.stat().st_size == manifest["files"][f"{run}/material/{name}"]["bytes"],
            "Wrong array",
        )
        return np.memmap(f, dtype=dt, mode="r", shape=shape)

    keys = mapped("keys.u64", "<u8", (n,))
    mouths = mapped("ports.u8", "u1", (n, 3))
    flux = mapped("electric.i8", "i1", (n, 8))
    reports = central_readings(archive, run, visited - {HOME})
    hands = {}
    mouth_labels = {}
    for a in sorted(visited):
        links, r = row(a)
        idx = int(np.searchsorted(keys, a))
        require(keys[idx] == a, "Wrong row")
        mouth_labels[a] = mouths[idx].tolist()
        if r[22] != 1:
            continue
        slot = int(r[23])
        b = links[slot]
        back = row(b)[0].index(a)
        ensure_word = int(row(b)[1][37 + back])
        code = (
            (8 | (int(r[31]) << 1) | int(r[32]))
            if r[2] == 1
            else (16 | ((int(r[35]) & 1) << 1) | (int(r[36]) & 1))
        )
        require(
            code == ensure_word
            and r[25] == mouths[idx, slot]
            and r[26] == mouths[int(np.searchsorted(keys, b)), back],
            "Clock custody differs",
        )
        hands[a] = dict(
            peer=b,
            ports=[slot, back],
            mouths=[int(r[25]), int(r[26])],
            chart=int(r[24]),
            trial=int(r[29]),
            quadrature_bits=int(r[33]),
            peer_word=code,
            exposure_words=list(unpack_from("<HH", r, 40)),
        )
    edges = sorted(
        {edge(a, b) for f in active for a, b in sides(f)}
        | {edge(a, b) for a, b, e in installations}
        | {edge(a, b) for a, b in SHARED}
        | {edge(g, b) for g in (GUARD, PRIVATE) for b in neighbours(g).values()}
    )
    initial = []
    for a, b in edges:
        x = int(flux[int(np.searchsorted(keys, a)), row(a)[0].index(b)])
        y = int(flux[int(np.searchsorted(keys, b)), row(b)[0].index(a)])
        require(x != -128 and x == -y, "Opposing archived field taps disagree")
        initial.append(x)
    rank_probes = {
        g: [(g, b) for b in neighbours(g).values()] for g in (GUARD, PRIVATE)
    }
    rows = b"".join(row(a)[1].tobytes() for a in sorted(visited))
    return dict(
        manifest_sha256=MANIFESTS[run],
        ordinary_rows_sha256=sha256(rows).hexdigest(),
        reporting_stations=sorted(visited),
        owners=owners,
        outside=OUTSIDE,
        source_words=len(words),
        lateral_design=design,
        primary_openings=[list(w) for w in sorted(words)],
        first_central_receipts=reports,
        archived_clock_bookings=hands,
        archived_mouth_labels=mouth_labels,
        central_terminal_status=int(row(HOME)[1][22]),
        primary_pairs=SHARED,
        birth_pairs=BIRTHS,
        root_face=centre,
        remote_minimum_hops=len(chosen) - 1,
        shortest_routes=len(shortest),
        shortest_routes_covering_all=len(choices),
        faces=active,
        station_faces=incident,
        installations=installations,
        instrument_faces=[active.index(f) for f in centres],
        edges=edges,
        archived_field=initial,
        guard_taps=rank_probes,
        ordinary_terminal_status={a: int(row(a)[1][22]) for a in sorted(visited)},
    )
