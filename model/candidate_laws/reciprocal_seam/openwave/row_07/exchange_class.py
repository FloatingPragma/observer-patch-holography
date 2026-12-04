"""Classify flat exchange phases of two vacancy-routed charges on one enrolled face and spur."""

import argparse
from collections import deque
from itertools import combinations
import json
from math import prod
from pathlib import Path

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from ...electric import swap_term
from ..receipts import matches
from ..row_04.local_visibility import aperture
from ..row_04.phase_domain import APERTURE_SHA256, require
from .exchange_routes import RING, SPUR, route_words


RECEIPT = Path(__file__).with_name("exchange-class.json")


def pair(left, right):
    return tuple(sorted((left, right)))


def closed_route(start, hops):
    occupied = set(start)
    walk = [pair(*start)]
    for source, target in hops:
        require(source in occupied and target not in occupied, "Hop must enter a vacancy")
        occupied.remove(source)
        occupied.add(target)
        walk.append(pair(*occupied))
    require(walk[-1] == walk[0], "Material route does not close")
    return walk


class Chamber:
    def __init__(self, ring, hub, spur):
        self.rim = tuple(zip(ring, ring[1:] + ring[:1]))
        self.links = {pair(*edge) for edge in (*self.rim, (hub, spur))}
        sites = sorted((*ring, spur))
        vertices = list(combinations(sites, 2))
        edges = sorted(pair(pair(a, p), pair(b, p))
                       for a, b in self.links for p in sites if p not in (a, b))
        neighbors = {v: [] for v in vertices}
        for a, b in edges:
            neighbors[a].append(b)
            neighbors[b].append(a)
        self.paths = {vertices[0]: [vertices[0]]}
        queue = deque(self.paths)
        tree = set()
        while queue:
            a = queue.popleft()
            for b in neighbors[a]:
                if b not in self.paths:
                    self.paths[b] = [*self.paths[a], b]
                    queue.append(b)
                    tree.add(pair(a, b))
        require(len(self.paths) == len(vertices), "Disconnected chamber")
        self.chords = [edge for edge in edges if edge not in tree]
        self.edges = set(edges)
        self.squares = []
        for (a, b), (c, d) in combinations(sorted(self.links), 2):
            if len({a, b, c, d}) == 4:
                self.squares.append([pair(a, c), pair(b, c), pair(b, d), pair(a, d), pair(a, c)])

    def cycle(self, route):
        require(route[0] == route[-1], "Configuration cycle must close")
        counts = dict.fromkeys(self.chords, 0)
        for a, b in zip(route, route[1:]):
            edge = pair(a, b)
            require(edge in self.edges, "Missing two-core gate")
            if edge in counts:
                counts[edge] += 1 if a < b else -1
        return sp.Matrix(list(counts.values()))

    def meters(self, route):
        """Transport the ordered wedge basis and the oriented native current at each hop."""
        flux = dict.fromkeys(self.links, 0)
        native = wedge = 1
        for a, b in zip(route, route[1:]):
            source, = set(a) - set(b)
            target, = set(b) - set(a)
            edge = pair(source, target)
            sense = 1 if source < target else -1
            term = swap_term(5, 0, sense * flux[edge])
            flux[edge] = sense * term.flux
            native *= term.amplitude
            # Exterior square of the *same* one-particle transposition.
            transported = tuple(target if p == source else p for p in a)
            wedge *= 1 if transported == b else -1
        rim_current = [flux[pair(a, b)] * (1 if a < b else -1) for a, b in self.rim]
        require(len(set(rim_current)) == 1 and sum(abs(v) for v in flux.values()) ==
                len(rim_current) * abs(rim_current[0]), "Stationary sources require closed current")
        cut = pair(*self.rim[0])
        peierls = prod(-1 for a, b in zip(route, route[1:])
                      if tuple(sorted(set(a) ^ set(b))) == cut)
        return native, wedge, rim_current[0], peierls


def routes():
    a, b = RING[0], RING[2]
    words = route_words()
    fork = words["tree"]
    rim = list(zip(RING, RING[1:] + RING[:1]))
    return {
        "junction_exchange": closed_route((a, b), fork),
        "one_core_winding": closed_route((a, SPUR), rim),
        "ring_exchange": closed_route((a, b), words["ring_cw"]),
        "reverse_ring_exchange": closed_route((a, b), words["ring_ccw"]),
        "two_junction_exchanges": closed_route((a, b), fork * 2),
        "matched_reference": closed_route((a, b), words["reference"]),
    }


def result():
    chart = aperture()
    chamber = Chamber(RING, RING[1], SPUR)
    anchored = RING.index(min(RING))
    forward = RING[anchored:] + RING[:anchored]
    require(any(face in (forward, forward[:1] + forward[:0:-1]) for face in chart.faces) and
            chamber.links <= set(chart.edges), "Exchange chamber must bind the native camera")
    paths = routes()
    relations = sp.Matrix.hstack(*(chamber.cycle(square) for square in chamber.squares))
    smith = smith_normal_form(relations, domain=sp.ZZ)
    diagonal = [abs(int(x)) for x in smith.diagonal() if x]
    basis = relations.row_join(chamber.cycle(paths["junction_exchange"])).row_join(
        chamber.cycle(paths["one_core_winding"]))
    determinant = int(basis.det())
    require(abs(determinant) == 1, "The two laboratory routes must generate integrally")
    coordinates = basis.inv()[-2:, :]

    def read(walk):
        exchange, winding = map(int, coordinates * chamber.cycle(walk))
        native, wedge, current, cut_sign = chamber.meters(walk)
        require(native == 1 and wedge == (-1)**(exchange % 2) and current == 3 * winding
                and cut_sign == (-1)**(winding % 2),
                "Local gates and the integral phase coordinates disagree")
        return {"exchange_coordinate": exchange, "winding_coordinate": winding,
                "rim_electric_thirds_per_edge": current, "native_gate_product": native,
                "exterior_square_sign": wedge, "one_body_pi_cut_sign": cut_sign}

    for left, right in chamber.chords:
        read(chamber.paths[left] + list(reversed(chamber.paths[right])))
    for square in chamber.squares:
        require(read(square)["exchange_coordinate"] == 0, "Independent moves must commute")
    chamber_counts = [sum(len(chart.neighbors[p] - set(face)) for p in face)
                      for face in chart.faces]
    return {"aperture_sha256": APERTURE_SHA256, "ring": list(RING), "hub": RING[1], "spur": SPUR,
            "enrolled_faces": len(chamber_counts), "faces_with_spur": sum(v > 0 for v in chamber_counts),
            "incident_spur_choices": sum(chamber_counts), "placements": len(chamber.paths),
            "vacancy_hops": len(chamber.edges), "fundamental_cycles": len(chamber.chords),
            "commutation_squares": len(chamber.squares), "square_smith_factors": diagonal,
            "first_homology_free_rank": len(chamber.chords) - len(diagonal),
            "completed_integer_basis_determinant": determinant,
            "controls": {name: read(path) for name, path in paths.items()}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = cli.parse_args()
    data = result()
    if args.verify:
        require(matches(RECEIPT, data), "Exchange class receipt differs")
    elif args.write:
        RECEIPT.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    else:
        print(json.dumps(data, indent=2))
