"""Least peak number of occupied–vacant seams for a complete transfer of three tagged constituents."""

import argparse
from collections import Counter, deque
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path

from model.executable_model.carrier import CELL_SEAMS, automorphisms
from ...electric import CHARGE_THIRDS, repair_terms, swap_term
from ...particles.colour_binding import KAPPA
from ..receipts import matches
from .tagged_composites import (
    PAIRS,
    SOURCE_SHA256,
    WEAK_B,
    WEAK_C,
    chamber,
    edge_boundaries,
    moments,
    pairings,
    partitions,
    singlet,
)


HERE = Path(__file__).resolve().parent
WEAK_PORTS = {"uud": (WEAK_C,), "udd": (WEAK_B, WEAK_C)}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def occupied(mask, port):
    return (mask >> port) & 1


def permute(mask, rotation):
    return sum(occupied(mask, i) << j for i, j in enumerate(rotation))


class CellOrbits:
    def __init__(self, internal, symmetries, mouths):
        self.rotations = [r for r in symmetries if all(r[p] == p for p in mouths)]
        self.key = [None] * 4096
        for mask in range(4096):
            if self.key[mask] is None:
                for r in self.rotations:
                    self.key[permute(mask, r)] = mask
        self.hops = {}
        for mask in set(self.key):
            self.hops[mask] = sorted(
                {
                    self.key[mask ^ (1 << a) ^ (1 << b)]
                    for a, b in internal
                    if occupied(mask, a) != occupied(mask, b)
                }
                - {mask}
            )


class Camera:
    def __init__(self):
        self.owners, self.edges, _ = chamber()
        internal = tuple(sorted(CELL_SEAMS))
        self.links = [(a // 12, a % 12, b // 12, b % 12) for a, b in self.edges if a // 12 != b // 12]
        symmetries = automorphisms(internal)
        self.cells = []
        for i in range(3):
            actual = sorted((a % 12, b % 12) for a, b in self.edges if a // 12 == b // 12 == i)
            require(actual == list(internal), "Incomplete native cell")
            mouths = [p for a, p, _, _ in self.links if a == i] + [q for _, _, b, q in self.links if b == i]
            self.cells.append(CellOrbits(internal, symmetries, mouths))
        self.internal_cut = [sum(occupied(s, a) ^ occupied(s, b) for a, b in internal) for s in range(4096)]

    def key(self, state):
        return tuple(cell.key[mask] for cell, mask in zip(self.cells, state, strict=True))

    def cut(self, state):
        return sum(self.internal_cut[s] for s in state) + sum(
            occupied(state[i], p) ^ occupied(state[j], q) for i, p, j, q in self.links
        )

    def adjacent(self, state):
        a, b, c = state
        for m in self.cells[0].hops[a]:
            yield m, b, c
        for m in self.cells[1].hops[b]:
            yield a, m, c
        for m in self.cells[2].hops[c]:
            yield a, b, m
        for i, p, j, q in self.links:
            if occupied(state[i], p) != occupied(state[j], q):
                primed = list(state)
                primed[i] = self.cells[i].key[state[i] ^ (1 << p)]
                primed[j] = self.cells[j].key[state[j] ^ (1 << q)]
                yield tuple(primed)

    def path(self, start, target, ceiling, meter=None):
        meter = self.cut if meter is None else meter
        start, target = self.key(start), self.key(target)
        if max(meter(start), meter(target)) > ceiling:
            return None, 0
        parents = {start: None}
        queue = deque([start])
        while queue:
            state = queue.popleft()
            if state == target:
                route = []
                while state is not None:
                    route.append(state)
                    state = parents[state]
                return route[::-1], len(parents)
            for other in self.adjacent(state):
                if other not in parents and meter(other) <= ceiling:
                    parents[other] = state
                    queue.append(other)
        return None, len(parents)

    def lift(self, start, path, target_mask):
        state = start
        steps = []
        for target in path[1:]:
            for a, b in self.edges:
                ca, p = divmod(a, 12)
                cb, q = divmod(b, 12)
                if occupied(state[ca], p) == occupied(state[cb], q):
                    continue
                primed = list(state)
                primed[ca] ^= 1 << p
                primed[cb] ^= 1 << q
                if self.key(primed) == target:
                    steps.append((a, b))
                    state = tuple(primed)
                    break
            else:
                raise ValueError("Orbit hop has no physical lift")
        # The receiver starts vacant; rotate the whole schedule there to hit the exact target.
        turn = next(r for r in self.cells[2].rotations if permute(state[2], r) == target_mask)

        def rename(site):
            return 24 + turn[site - 24] if site >= 24 else site

        return [(rename(a), rename(b)) for a, b in steps]


def shortest_inside(edges, allowed, start, target):
    parents = {start: None}
    queue = deque([start])
    while queue and target not in parents:
        v = queue.popleft()
        for a, b in edges:
            if v not in (a, b):
                continue
            w = a + b - v
            if w in allowed and w not in parents:
                parents[w] = v
                queue.append(w)
    route = [target]
    while parents[route[-1]] is not None:
        route.append(parents[route[-1]])
    return route[::-1]


def relaxed_meter(camera, n, weak_count):
    """Lower bound on twice the material mean, for any placement of the three named pairs."""

    def value(state):
        cut = camera.cut(state)
        used_mouths = sum(occupied(state[i], p) + occupied(state[j], q) for i, p, j, q in camera.links)
        # The degree sum on occupied ports counts internal occupied bonds twice.
        occupied_bonds = (5 * n + used_mouths - cut) // 2
        # A weak-weak bond costs zero. An original antisymmetric pair costs one; other occupied bonds cost 1/2.
        return 17 * cut + occupied_bonds - (weak_count == 2)

    return value


def transfer(camera, name):
    weak = WEAK_PORTS[name]
    ports = sorted([p for pair in PAIRS for p in pair] + list(weak))
    mask = sum(1 << p for p in ports)
    start, target = (0, mask, 0), (0, 0, mask)
    profile = [min(v for s, v in enumerate(camera.internal_cut) if s.bit_count() == k) for k in range(13)]
    n = len(ports)
    lower = max(
        profile[k] + min(profile[i] + profile[n - k - i] for i in range(n - k + 1)) for k in range(n + 1)
    )
    failures = []
    for ceiling in range(lower, len(camera.edges) + 1):
        path, count = camera.path(start, target, ceiling)
        if path is not None:
            break
        failures.append([ceiling, count])
    else:
        raise ValueError("No complete transfer")
    # For b boundary edges and g occupied gateway mouths, the number of occupied bonds is
    # (5*n+g-b)/2. Only a pair of identical weak stocks can remove its half-unit exchange term.
    weak_pair = int(len(weak) == 2)
    twice_mean_floor = (33 * ceiling + 5 * n - 2 * weak_pair + 1) // 2
    meter = relaxed_meter(camera, n, len(weak))
    energy_path, _ = camera.path(start, target, twice_mean_floor, meter)
    require(energy_path is not None, "No route at the proposed material lower bound")
    route = camera.lift(start, energy_path, mask)
    tokens = {p + 12: p for p in ports}
    stages = []
    for edge in [None, *route]:
        if edge is not None:
            move(tokens, *edge)
        cut = sum((a in tokens) != (b in tokens) for a, b in camera.edges)
        bonds = {
            tuple(sorted((tokens[a], tokens[b]))) for a, b in camera.edges if a in tokens and b in tokens
        }
        stages.append((17 * cut + len(bonds), bonds))
    # Try the inequivalent assignments of weak stocks and antisymmetric pairs to the moving ports.
    # A successful assignment is implemented by real swaps at both ends.
    for moving_weak in combinations(ports, len(weak)):
        for pairing in pairings(tuple(p for p in ports if p not in moving_weak)):
            peak = max(
                base + sum(pair in bonds for pair in pairing) - (moving_weak in bonds)
                for base, bonds in stages
            )
            if peak == twice_mean_floor:
                desired = dict(zip(moving_weak, weak, strict=True))
                for to_pair, from_pair in zip(pairing, PAIRS, strict=True):
                    desired.update(zip(to_pair, from_pair, strict=True))
                tokens = {p + 12: p for p in ports}
                setup = arrange(camera.edges, tokens, {p + 12: t for p, t in desired.items()})
                for edge in route:
                    move(tokens, *edge)
                restore = arrange(camera.edges, tokens, {p + 24: p for p in ports})
                return {
                    "ports": ports,
                    "start_cut": camera.cut(start),
                    "arrival_cut": camera.cut(target),
                    "allocation_lower_bound": lower,
                    "excluded_sublevels_and_orbit_counts": failures,
                    "minimum_peak_cut": ceiling,
                    "minimum_peak_material_mean": str(Fraction(twice_mean_floor, 2)),
                    "tag_setup": setup,
                    "delivery": route,
                    "tag_sort": restore,
                }
    raise ValueError("No complete tagged route attained the material lower bound")


def move(tokens, a, b):
    x, y = tokens.pop(a, None), tokens.pop(b, None)
    if x is not None:
        tokens[b] = x
    if y is not None:
        tokens[a] = y


def arrange(edges, tokens, desired):
    require(set(tokens) == set(desired), "Wrong occupied ports for material registration")
    swaps = []
    for dest, tag in sorted(desired.items()):
        if tokens[dest] == tag:
            continue
        here = next(p for p, v in tokens.items() if v == tag)
        path = shortest_inside(edges, set(tokens), here, dest)
        outward = list(zip(path, path[1:]))
        for a, b in outward + outward[:-1][::-1]:
            move(tokens, a, b)
            swaps.append((a, b))
    require(tokens == desired, "Endpoint registration failed")
    return swaps


def pair_overlaps():
    """Exchange readings on the transported colour state, indexed by the two original ports."""
    state = singlet(PAIRS)
    ports = [p for pair in PAIRS for p in pair]
    overlaps = {}
    for a in ports:
        for b in ports:
            amplitude = 0
            for word, coefficient in state.items():
                swapped = list(word)
                swapped[a], swapped[b] = swapped[b], swapped[a]
                amplitude += coefficient * state.get(tuple(swapped), 0)
            overlaps[a, b] = Fraction(amplitude, len(state))
    return overlaps


def read_shape(camera, tokens, weak, overlaps):
    cut = 0
    exchange = Fraction(0)
    for a, b in camera.edges:
        x, y = tokens.get(a), tokens.get(b)
        if x is None and y is None:
            continue
        if x is None or y is None:
            cut += 1
            overlap = 0
        elif x in weak or y in weak:
            overlap = int(x in weak and y in weak)
        else:
            overlap = overlaps[x, y]
        exchange += Fraction(1 - overlap, 2)
    return cut, 8 * cut + exchange


def read_delivery(camera, name, trial):
    weak = WEAK_PORTS[name]
    ports = trial["ports"]
    # The port labels index external references. A full permutation transports their arbitrary joint state.
    tokens = {p + 12: p for p in ports}
    canonical = {tuple(sorted(edge)) for edge in camera.edges}
    history = Counter()
    overlaps = pair_overlaps()
    cuts, means = [], []
    disconnected = []
    steps = trial["tag_setup"] + trial["delivery"] + trial["tag_sort"]
    for tick in range(len(steps) + 1):
        cut, mean = read_shape(camera, tokens, weak, overlaps)
        cuts.append(cut)
        means.append(mean)
        seen = {next(iter(tokens))}
        while True:
            adjacent = {
                b for edge in camera.edges for a, b in (edge, edge[::-1]) if a in seen and b in tokens
            }
            if adjacent <= seen:
                break
            seen |= adjacent
        if seen != set(tokens):
            disconnected.append(tick)
        if tick == len(steps):
            break
        a, b = sorted(steps[tick])
        require((a, b) in canonical, "An exchange left the native camera")
        x, y = tokens.pop(a, None), tokens.pop(b, None)

        def label(tag):
            return 0 if tag is None else 5 if tag in weak else 1

        term = swap_term(label(x), label(y), history[a, b])
        history[a, b] = term.flux
        if x is not None:
            tokens[b] = x
        if y is not None:
            tokens[a] = y
    require(
        tokens == {p + 24: p for p in ports} and max(cuts) == trial["minimum_peak_cut"],
        "Threshold witness changed its receiver or its peak",
    )
    # Verify coherence on every labelled input column, including the 27-dimensional three-tag subspace.
    colour_ports = sorted(p for pair in PAIRS for p in pair)
    for labels in product((1, 2, 3), repeat=len(colour_ports)):
        prepared = dict(zip(colour_ports, labels, strict=True))
        prepared.update(dict.fromkeys(weak, 5))
        word = [prepared.get(i - 12, 0) for i in range(36)]
        field = Counter()
        for edge in steps:
            a, b = sorted(edge)
            term = swap_term(word[a], word[b], field[a, b])
            require(term.amplitude == 1 and term.collar is None, "A basis column gained a phase or record")
            word[a], word[b], field[a, b] = term.left, term.right, term.flux
        require(
            word == [prepared.get(i - 24, 0) for i in range(36)] and field == history,
            "The route leaks a colour label to an electric record",
        )
    for a, b in product((0, 1, 2, 3, 5), repeat=2):
        terms = repair_terms(a, b)
        require(
            len(terms) == 1
            and (terms[0].left, terms[0].right, terms[0].flux, terms[0].amplitude, terms[0].collar)
            == (a, b, 0, 1, None),
            "Quiet primary service moved matter",
        )
    flux_to_receiver = sum(j for (a, b), j in history.items() if b >= 24 and a < 24)
    delivered = sum(CHARGE_THIRDS[5 if p in weak else 1] for p in ports)
    require(-flux_to_receiver == delivered, "Gateway meter disagrees with delivered charge")
    require(
        max(means) == Fraction(trial["minimum_peak_material_mean"]), "The material lower bound was missed"
    )
    endpoint = []
    _, bounds = edge_boundaries()
    breakup = min(
        KAPPA * sum(bounds[i] for i in fragment) for fragment in partitions(len(ports)) if len(fragment) > 1
    )
    for cell, mean in ((1, means[0]), (2, means[-1])):
        independent, variance, charge, _ = moments(camera.edges, weak, base=12 * cell)
        require(independent == mean and charge == delivered, "Independent link-word calculation disagrees")
        require(mean < breakup, "Cantelli's lower bound requires a mean below the breakup floor")
        below_floor = (breakup - mean) ** 2 / ((breakup - mean) ** 2 + variance)
        endpoint.append(
            {
                "owner": camera.owners[cell],
                "mean": str(mean),
                "variance": str(variance),
                "breakup_floor": breakup,
                "tags_then_below_floor_at_least": str(below_floor),
                "below_floor_then_tags_at_least": str(below_floor**2),
            }
        )
    return {
        "cuts_by_booking": cuts,
        "mean_material_meter_by_booking": list(map(str, means)),
        "ordered_joint_readings": endpoint,
        "peak_material_mean_on_witness": str(max(means)),
        "disconnected_ticks": disconnected,
        "receiver_charge_thirds": delivered,
        "nonzero_final_electric_changes": [[a, b, j] for (a, b), j in sorted(history.items()) if j],
        "coherent_basis_columns": 3**6,
    }


def report():
    camera = Camera()
    trials = {}
    for name in WEAK_PORTS:
        case = transfer(camera, name)
        case.update(read_delivery(camera, name, case))
        trials[name] = case
    return {
        "chamber_sha256": SOURCE_SHA256,
        "owners": camera.owners,
        "edges": len(camera.edges),
        "mouth_stabilizers": [len(cell.rotations) for cell in camera.cells],
        "ordered_joint_reading_assumptions": {
            "instrument": "Ideal Lüders projections for the original tags and for material energy below breakup.",
            "evidence": "Exact endpoint energy moments give one-sided probability bounds for each test order.",
        },
        "complete_native_transfers": trials,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        require(matches(HERE / "transfer-barrier.json", result), "Different complete-transfer barrier")
        print("Verified both minimax load barriers and the full signed receiver channels.")
    else:
        print(json.dumps(result, indent=2))
