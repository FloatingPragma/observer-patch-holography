"""Replay a carrier-parked electric pulse and audit the transverse channel."""

import argparse
from collections import defaultdict, deque
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP

from ...electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ...engine import native_inputs
from ..row_01.closed_cut import read as closed_cut


RUNS = Path(__file__).resolve().parents[2] / "runs"
OUT = Path(__file__).with_name("finite-pulse.json")
SOURCE_LEVEL_1 = (10, (11, 9, 6, 7, 4, 8))
SOURCE_LEVEL_202 = (1597173463, (1597173462, 1597173417, 1597173422, 1597173410, 1597173457, 1597173468))
STEP = Fraction(1, 3)


def edge(a, b):
    return (min(a, b), max(a, b))


def sides(face):
    return tuple(zip(face, (*face[1:], face[0]), strict=True))


def enrolled_faces(graph, edges):
    """Trace the physical faces incident to the registered reciprocal slots."""
    seen, faces = set(), []
    for origin, outgoing in graph.items():
        for entry in range(len(outgoing)):
            start = local = (origin, entry)
            face = []
            while local[0] in graph and local not in seen:
                seen.add(local)
                a, s = local
                face.append(a)
                peer, reciprocal = graph[a][s]
                local = peer, (reciprocal+1) % 3
            if face and local == start:
                assert len(face) in (5, 6) and len(set(face)) == len(face)
                if all(edge(a, b) in edges for a, b in sides(tuple(face))):
                    faces.append(tuple(face))
    return tuple(faces)


def level_1_chart():
    register = json.loads((RUNS / "manifest.json").read_text())["runs"]
    run = next(r for r in register if r["level"] == 1 and r["seed"] == 2026120113)
    path = RUNS / run["archive"]
    assert sha256(path.read_bytes()).hexdigest() == run["archive_sha256"]
    with np.load(path, allow_pickle=False) as archive:
        graph, reverse, rows = (archive[k] for k in ("neighbors", "reverse", "primary_rows"))
    ports, loads = native_inputs(graph, reverse, rows)
    donor, loop = SOURCE_LEVEL_1
    home = loop[0]
    slot = next(slot for slot, peer in ports[donor] if peer == home)
    assert (loads[donor], loads[home], rows[donor, 4+slot] >> 4) == (2, 0, 1)
    g = {a: tuple(zip(map(int, row), map(int, reverse[a]), strict=True)) for a, row in enumerate(graph)}
    return {"archive_sha256": run["archive_sha256"]}, dict(enumerate(ports)), g


def level_202_chart(material):
    raw = json.loads(closed_cut.OUT.read_text())["archive"]
    if material:
        assert closed_cut.archive(material) == raw
    closed_cut.chart(raw)  # Check source receipt, rank and the registered route.
    g = {int(a): tuple(tuple(item[:2]) for item in row[-1]) for a, row in raw["native_rows"].items()}
    ports = {int(a): [(slot, b) for slot, (b, _, _, _, _, enrolled) in enumerate(row[-1])
                      if b in g and enrolled] for a, row in raw["native_rows"].items()}
    for a, links in ports.items():
        for s, b in links:
            assert (g[a][s][1], a) in ports[b]
    return {"slice_manifest_sha256": raw["run_digest"]}, ports, g


def charge_reference(ports, donor, loop):
    """Keep three colour references off the route, on the nearest enrolled paths."""
    seen, routes = {donor, *loop}, deque([(donor,)])
    flux = defaultdict(int)
    references = []
    while routes and len(references) < 3:
        path = routes.popleft()
        a = path[-1]
        if a != donor:
            references.append(a)
            for b, c in zip(path, path[1:]):
                flux[edge(b, c)] += -1 if b < c else 1
        for peer in sorted(peer for _, peer in ports[a] if peer not in seen):
            seen.add(peer)
            routes.append((*path, peer))
    assert len(references) == 3
    return references, flux


def pick_receivers(faces, loop, excluded):
    """Fix the first clean seam at each of two face-adjacency distances."""
    face_edges = [{edge(a, b) for a, b in sides(face)} for face in faces]
    reached = {edge(a, b) for a, b in sides(loop)}
    receivers = []
    for _ in range(2):
        new = set.union(*(rim for rim in face_edges if rim & reached)) - reached
        receivers.append(min(pair for pair in new if excluded.isdisjoint(pair)))
        reached.update(new)
    return tuple(receivers)


def prepare(edges, faces, reference_flux, references, donor, home, route):
    field = ElectricField(edges, reference_flux, faces=faces)
    stocks = dict.fromkeys(field.divergence(), WEAK_UP)
    stocks.update(dict.fromkeys(references, 1))
    stocks[donor], stocks[home] = DOUBLE, VACANT
    assert field.divergence() == {owner: CHARGE_THIRDS[s] for owner, s in stocks.items()}
    # The original upper partner's sign selects the lower weak component at home.
    birth = next(t for t in repair_terms(DOUBLE, VACANT, field.read(donor, home)) if t.right == WEAK_DOWN)
    field.apply_term(donor, home, birth)
    stocks[donor], stocks[home] = birth.left, birth.right
    if route:
        for a, b in sides(route):
            term = swap_term(stocks[a], stocks[b], field.read(a, b))
            field.apply_term(a, b, term)
            stocks[a], stocks[b] = term.left, term.right
    return field, stocks


def pulse(chart, source):
    run, ports, graph = chart
    donor, loop = source
    enrolled = {edge(a, b) for a, links in ports.items() for _, b in links}
    edges = tuple(sorted(enrolled))
    faces = enrolled_faces(graph, enrolled)
    assert any(loop in tuple(f[i:]+f[:i] for i in range(len(f))) for f in faces)
    references, reference_flux = charge_reference(ports, donor, loop)
    receivers = pick_receivers(faces, loop, {donor, *loop, *references})
    reversed_loop = (loop[0], *reversed(loop[1:]))
    fields = [prepare(edges, faces, reference_flux, references, donor, loop[0], route)
              for route in ((), loop, reversed_loop, loop)]
    assert all(stocks == fields[0][1] for _, stocks in fields)
    charge = {a: CHARGE_THIRDS[s] for a, s in fields[0][1].items()}
    stationary, forward, reverse, parked_control = (field for field, _ in fields)
    oriented_loop = {edge(a, b): 3 if a < b else -3 for a, b in sides(loop)}
    assert {e: forward.read(*e)-stationary.read(*e) for e in edges} == {e: oriented_loop.get(e, 0) for e in edges}
    field_difference = []
    readings = [[] for _ in receivers]
    for tick in range(7):
        assert all(field.divergence() == charge for field, _ in fields)
        diff = {e: forward.read(*e)-stationary.read(*e) for e in edges}
        assert all(reverse.read(*e)-stationary.read(*e) == -diff[e] for e in edges)
        field_difference.append(diff)
        for receiver, record in zip(receivers, readings, strict=True):
            assert parked_control.read(*receiver) == 0
            record.append(str(Fraction(diff[receiver], 3)))
        if tick < 6:
            for field in (stationary, forward, reverse):
                field.step(STEP)

    # Independent recurrence in signed seam readings, eliminating the face variable.
    for previous, present, following in zip(field_difference, field_difference[1:], field_difference[2:]):
        cc_t = defaultdict(int)
        for face in faces:
            boundary = [(edge(a, b), 1 if a < b else -1) for a, b in sides(face)]
            curl = sum(sign * present[e] for e, sign in boundary)
            for e, sign in boundary:
                cc_t[e] += sign * curl
        assert all(following[e] - 2*present[e] + previous[e] == -(STEP**2) * cc_t[e] for e in edges)
    first = [next(t for t, q in enumerate(history) if Fraction(q)) for history in readings]
    assert first == [1, 2]
    return {**run, "birth": [donor, loop[0]], "closed_booked_route": loop,
            "compensators": references, "enrolled_seams": len(edges), "intact_faces": len(faces),
            "native_field_step": str(STEP), "matter_changed_after_release": False,
            "receivers": [{"signed_seam": receiver, "first_nonzero_step": tick,
                           "loop_minus_parked_in_e": history, "reverse_loop_sign": -1, "curl_off": "0"}
                          for receiver, tick, history in zip(receivers, first, readings, strict=True)]}


def tangent_modes():
    """Exact Fourier readouts on the regular periodic honeycomb comparison."""
    modes = []
    for p, q in product(range(4), repeat=2):
        z, w = sp.I**p, sp.I**q
        divergence = sp.Matrix([[1, 1, 1], [-1, -1/z, -1/w]])
        curl_boundary = sp.Matrix([w/z-1, 1-w, w-w/z]).applyfunc(sp.simplify)
        assert (divergence*curl_boundary).applyfunc(sp.simplify) == sp.zeros(2, 1)
        rank = curl_boundary.rank()
        lam = sp.simplify((curl_boundary.H*curl_boundary)[0])
        assert rank == (0 if (p, q) == (0, 0) else 1)
        assert 3-divergence.rank() == (2 if rank == 0 else rank)
        # The source-free transfer on the single E and B modal amplitudes.
        h = sp.Rational(STEP)
        transfer = sp.Matrix([[1-h*h*lam, h], [-h*lam, 1]])
        assert sp.simplify(transfer.det()) == 1
        modes.append({"momentum_quarter_turns": [p, q], "face_boundary_eigenvalue": int(lam),
                      "propagating_electric_rank": rank, "cosine_per_step": str(transfer.trace()/2)})
    cos_by_momentum = {tuple(m["momentum_quarter_turns"]): Fraction(m["cosine_per_step"]) for m in modes}
    first, second = cos_by_momentum[1, 0], cos_by_momentum[2, 0]
    same_speed = 2*first**2-1
    assert (first, second, same_speed) == (Fraction(7, 9), Fraction(5, 9), Fraction(17, 81))
    return {"modes": modes, "double_momentum_control": {"first_cosine": str(first),
            "second_cosine": str(second), "second_cosine_if_linear_frequency": str(same_speed)}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument("--verify", action="store_true")
    actions.add_argument("--write", action="store_true")
    parser.add_argument("--material", type=Path, help="authenticate the compact Level 202 chart against the raw tables")
    args = parser.parse_args()
    report = json.dumps({"level_1_sphere": pulse(level_1_chart(), SOURCE_LEVEL_1),
                         "level_202_slice": pulse(level_202_chart(args.material), SOURCE_LEVEL_202),
                         "regular_tangent_modes": tangent_modes()}, indent=2)+"\n"
    if args.write:
        OUT.write_text(report)
    elif args.verify and report != OUT.read_text():
        parser.exit(1, "Field replay differs from the registered observer records.\n")
    else:
        print(report, end="")


if __name__ == "__main__":
    main()
