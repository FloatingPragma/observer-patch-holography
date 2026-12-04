"""Certify the least squared electric contrast of a separated fractional charge."""

import argparse
from collections import defaultdict, deque
from fractions import Fraction
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from ..receipts import matches
from .source_chart import CAMERA_SHA256, MANIFEST_SHA256, booking_bank, load_chart, pinned


HERE = Path(__file__).resolve().parent
SCALE = 2**23
MICRO = 10**6
TEN_FACE_SHA256 = "284cbed4175bf6a2fc33d2dd22cde02ce253f4cacaa70db2804d2f5d1f5af77d"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def distances(neighbors, start):
    depth = {start: 0}
    pending = deque([start])
    while pending:
        a = pending.popleft()
        for b in neighbors[a]:
            if b not in depth:
                depth[b] = depth[a] + 1
                pending.append(b)
    return depth


class FlowMinimum:
    """Positive unit conductance on each observed seam, with optional boundary short."""

    def __init__(self, source, edges, boundary=()):
        boundary = set(boundary)
        representative = min(boundary) if boundary else None
        mapped = {p: representative if p in boundary else p for edge in edges for p in edge}
        self.root = mapped[source]
        self.index = {self.root: 0}
        self.parent = []
        graph = defaultdict(list)
        pairs = []
        for a, b in edges:
            left, right = mapped[a], mapped[b]
            if left != right:
                pairs.append((left, right))  # Keep parallel seams after the boundary short.
                graph[left].append(right)
                graph[right].append(left)
        self.parent.append(-1)
        queue = deque([self.root])
        while queue:
            a = queue.popleft()
            for b in graph[a]:
                if b not in self.index:
                    self.index[b] = len(self.index)
                    self.parent.append(self.index[a])
                    queue.append(b)
        self.terminals = {p: self.index[label] for p, label in mapped.items() if label in self.index}
        edges_in_component = [(self.index[a], self.index[b]) for a, b in pairs if a in self.index]
        self.left, self.right = np.asarray(edges_in_component, dtype=int).reshape(-1, 2).T
        a, b = self.left, self.right
        n = len(self.index)
        one = np.ones(len(a))
        laplacian = coo_matrix((np.concatenate((one, one, -one, -one)),
                                (np.concatenate((a, b, a, b)), np.concatenate((a, b, b, a)))),
                               shape=(n, n)).tocsc()
        self.solve = splu(laplacian[1:, 1:]).solve if n > 1 else None
        self.cache = {}

    def bracket(self, terminal):
        """Return rigorous lower and upper numerators in units of 1/SCALE²."""
        target = self.terminals[terminal]
        if target == 0:
            return 0, 0
        if target in self.cache:
            return self.cache[target]
        q = np.zeros(len(self.index) - 1)
        q[target - 1] = 1
        potential = [0, *(round(float(x) * SCALE) for x in self.solve(q))]
        residual = [0] * len(potential)
        residual[0], residual[target] = -SCALE, SCALE
        norm = 0
        for a, b in zip(self.left, self.right, strict=True):
            gradient = potential[a] - potential[b]
            residual[a] -= gradient
            residual[b] += gradient
            norm += gradient * gradient
        # Send each vertex's remaining divergence toward the root on its tree edge.
        correction_norm = 0
        for vertex in range(len(potential) - 1, 0, -1):
            rem = residual[vertex]
            residual[self.parent[vertex]] += rem
            correction_norm += rem * rem
        require(residual[0] == 0, "Tree correction failed to balance")
        # Dual lower bound 2<q,p> - ||D^T p||². The corrected feasible
        # flow attains this bound plus the squared norm of the tree correction.
        lower = 2 * SCALE * potential[target] - norm
        require(lower > 0 and correction_norm * MICRO < SCALE**2,
                "Unresolved terminal potential")
        self.cache[target] = (lower, lower + correction_norm)
        return self.cache[target]


def enclosure(bracket):
    """Outward integer rounding in millionths of (e/3)²."""
    low, high = bracket
    return [low * MICRO // SCALE**2, -(-high * MICRO // SCALE**2)]


def constraints(panel):
    """Largest certified split within a shell and largest reversal between shells."""
    split = None
    reversal = None
    reliable = [r for r in panel if r["distance_fixed_externally"]]
    for high in reliable:
        for low in reliable:
            margin = high["wired"][0] - low["open"][1]
            if high["hops"] > low["hops"] or margin <= 0:
                continue
            candidate = (margin, -high["terminal"], -low["terminal"])
            if high["hops"] == low["hops"]:
                if split is None or candidate > split:
                    split = candidate
            elif reversal is None or candidate > reversal:
                reversal = candidate
    by_id = {r["terminal"]: r for r in panel}

    def witness(w):
        if w is None:
            return None
        margin, neg_high, neg_low = w
        return {"higher_cost": by_id[-neg_high], "lower_cost": by_id[-neg_low],
                "gap_at_least_millionths": margin}

    return {"same_distance": witness(split), "closer_costs_more": witness(reversal)}


def survey(chart, radius):
    source, first = chart.donor, chart.home
    from_source = distances(chart.neighbors, source)
    from_first = distances(chart.neighbors, first)
    require(first in chart.neighbors[source] and from_source == chart.journal_distance,
            "Source or enrolled clock disagrees with the archive")
    boundary = {p for p, ring in chart.rings.items() if ring == radius}
    opened = FlowMinimum(source, chart.edges)
    shorted = FlowMinimum(source, chart.edges, boundary)
    panel = []
    for target, hops in sorted(from_source.items()):
        if from_first[target] + 1 != hops:
            continue
        free = enclosure(opened.bracket(target))
        wired = enclosure(shorted.bracket(target))
        require(wired[0] <= free[1] and free[0] <= hops * MICRO, "Invalid Rayleigh bound")
        # An exterior shortcut must first reach ring r, leave and return,
        # then reach the destination from the ring in at least r-ring(t) steps.
        fixed = target in chart.exterior_certified
        panel.append({"terminal": target, "hops": hops, "ring": chart.rings[target],
                      "distance_fixed_externally": fixed, "open": free, "wired": wired})
    return panel


def exact_minimum(edges, source, terminal, boundary=()):
    """Independent rational calculation by eliminating junctions with the star-mesh rule."""
    boundary = set(boundary)
    bus = min(boundary) if boundary else None
    conductance = defaultdict(dict)
    for a, b in edges:
        a = bus if a in boundary else a
        b = bus if b in boundary else b
        if a != b:
            conductance[a][b] = conductance[b][a] = conductance[a].get(b, 0) + Fraction(1)
    source = bus if source in boundary else source
    terminal = bus if terminal in boundary else terminal
    if source == terminal:
        return Fraction(0)
    others = set(conductance) - {source, terminal}
    while others:
        p = min(others, key=lambda a: (len(conductance[a]), a))
        others.remove(p)
        neighbors = sorted(conductance.pop(p).items())
        total = sum(g for _, g in neighbors)
        for i, (a, ga) in enumerate(neighbors):
            del conductance[a][p]
            for b, gb in neighbors[:i]:
                g = conductance[a].get(b, 0) + ga * gb / total
                conductance[a][b] = conductance[b][a] = g
    return 1 / conductance[source][terminal]


def series_tail(chart, panel):
    """An interior terminal with no bypass contributes one squared unit per series edge."""
    by_id = {r["terminal"]: r for r in panel}
    tails = []
    for end in by_id:
        if len(chart.neighbors[end]) != 1:
            continue
        prev, p = None, end
        tail = []
        while p in by_id and chart.rings[p] < chart.radius and len(chart.neighbors[p] - {prev}) == 1:
            tail.append(p)
            prev, p = p, next(iter(chart.neighbors[p] - {prev}))
        if p in by_id and tail:
            tails.append([p, *reversed(tail)])
    if not tails:
        return None
    chain = min(tails, key=lambda t: (-len(t), t))
    start, end = by_id[chain[0]], by_id[chain[-1]]
    n = len(chain) - 1
    for circuit in ("open", "wired"):
        lo, hi = start[circuit]
        elo, ehi = end[circuit]
        require(elo - hi <= n * MICRO <= ehi - lo, "Interior series control violated")
    return {"owners": chain, "added_hops": n, "added_square_sum": n}


def historical_transfer(chart, panel):
    earlier = pinned(HERE.parent / "row_12/colour_string_tests/electric-separation.json", TEN_FACE_SHA256)
    source, home = earlier["opening_gateway"]
    require((source, home) == (chart.donor, chart.home)
            and earlier["native_manifest_sha256"] == MANIFEST_SHA256, "Different fractional passage")
    edges = [tuple(e) for e in earlier["edges"]]
    allowed = [e for e in edges if e in chart.primary]
    refused = set(edges) - set(allowed)
    require(refused <= set(chart.refused) and len(allowed) == earlier["enrolled_edges"],
            "Missing facing receipt on the former aperture")
    lookup = {r["terminal"]: r for r in panel}
    results = []
    for case in earlier["cases"]:
        t = case["receiver"]
        previous = exact_minimum(edges, source, t)
        require(previous == Fraction(case["minimum_square_sum"]), "Ten-face comparator did not replay")
        res = lookup[t]
        lo, hi = res["wired"][0], res["open"][1]
        disposition = "inside"
        if previous * MICRO < lo:
            disposition = "below"
        elif previous * MICRO > hi:
            disposition = "above"
        results.append({"terminal": t, "ten_face_minimum": str(previous),
                        "same_edges_with_refusals_removed": str(exact_minimum(allowed, source, t)),
                        "enrolled_completion_millionths": [lo, hi], "ten_face_relative_to_bounds": disposition})
    opening, = [r for r in earlier["cases"] if r["receiver"] == home]
    readings = [[a, b, q] for (a, b), q in zip(edges, opening["minimum_pointers"], strict=True)
                if (a, b) in refused]
    return {"ten_face_sha256": TEN_FACE_SHA256, "registered_seams": len(edges),
            "enrolled": len(allowed), "refused_seam_readings_in_opening_minimum": readings, "cases": results}


def native_openings(chart):
    boundary = {p for p in chart.owners if chart.rings[p] == chart.radius}
    cases = []
    for passage in booking_bank(chart)["neutral_colour_bookings"]:
        a, b = passage["donor"], passage["home"]
        numerator_bounds = FlowMinimum(a, chart.edges).bracket(b)
        exact = exact_minimum(chart.edges, a, b)
        require(numerator_bounds[0] <= exact * SCALE**2 <= numerator_bounds[1],
                "The exact open minimum falls outside the flow certificate")
        free = enclosure(numerator_bounds)
        wired = enclosure(FlowMinimum(a, chart.edges, boundary).bracket(b))
        require(wired[0] <= free[1] and free[0] <= MICRO, "Invalid native one-hop bound")
        denominator = exact.denominator
        while denominator % 3 == 0:
            denominator //= 3
        cases.append({"donor": a, "home": b, "in_row12_cohort": passage["in_row12_cohort"],
                      "enrolled_completion_millionths": [wired[0], free[1]],
                      "open_exact": str(exact), "open_excluded_at_finite_third_steps": denominator > 1,
                      "open_attained_on_booked_hop": exact == 1})
    held = [c for c in cases if not c["in_row12_cohort"]]
    high = max(held, key=lambda c: c["enrolled_completion_millionths"][0])
    low = min(held, key=lambda c: c["enrolled_completion_millionths"][1])
    return {"cases": cases, "outside_row12_cohort": len(held),
            "open_minima_excluded_at_finite_third_steps": sum(
                item["open_excluded_at_finite_third_steps"] for item in cases),
            "higher_held_opening": [high["donor"], high["home"]],
            "lower_held_opening": [low["donor"], low["home"]],
            "held_gap_at_least_millionths": high["enrolled_completion_millionths"][0]
            - low["enrolled_completion_millionths"][1]}


def report():
    panels = []
    all_panels = {}
    for radius in (8, 12, 16, 24):
        chart = load_chart(radius=radius)
        panel = survey(chart, radius)
        all_panels[radius] = {r["terminal"]: r for r in panel}
        panels.append({"radius": radius, "reachable_owners": len(chart.journal_distance),
                       "eligible_terminals": len(panel),
                       "externally_fixed_distances": sum(r["distance_fixed_externally"] for r in panel),
                       "booked_hop": next(r for r in panel if r["terminal"] == chart.home),
                       "interior_series": series_tail(chart, panel), **constraints(panel)})
    # Select on the inner survey alone, then open both withheld outer annuli.
    inner = next(p for p in panels if p["radius"] == 12)
    targets = sorted({inner[k][arm]["terminal"] for k in ("same_distance", "closer_costs_more")
                      for arm in ("higher_cost", "lower_cost")})
    forecasts = []
    for t in targets:
        records = [all_panels[r][t] for r in (12, 16, 24)]
        for small, big in zip(records, records[1:]):
            require(small["distance_fixed_externally"] and small["hops"] == big["hops"]
                    and small["wired"][0] <= big["wired"][1]
                    and small["open"][1] >= big["open"][0], "Outer annulus violates the prediction")
        forecasts.append({"target": t, "hops": records[0]["hops"],
                          "open_millionths_at_radii_12_16_24": [x["open"] for x in records],
                          "wired_millionths_at_radii_12_16_24": [x["wired"] for x in records]})
    return {"run": "level202-r7904", "manifest_sha256": MANIFEST_SHA256, "camera_sha256": CAMERA_SHA256,
            "donor": chart.donor, "booked_home": chart.home,
            "interval_units": "millionths of the squared electric contrast in (e/3)^2", "panels": panels,
            "inner_witnesses_on_outer_annuli": forecasts, "ten_face_transfer": historical_transfer(chart, panel),
            "native_booked_openings": native_openings(chart)}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        require(matches(HERE / "relaxed-potential.json", result), "Different separation bounds")
        print("Verified open and wired separation bounds on all four enrolled apertures.")
    else:
        print(json.dumps(result, indent=2))
