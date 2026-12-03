"""Classify magnetic records of a released pair on every enrolled hexagon of a Level 202 camera."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...electric import SHARP_STOCKS, repair_terms
from ..receipts import matches


HERE = Path(__file__).resolve().parent
APERTURE_SHA256 = "de1d0a637387f348154a8cbeba6578b70a9e062789adac0b318fba2596782020"
CLASSES = ("static", "three_tick_return", "magnetically_distinct_at_every_positive_tick")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def enrolled_hexagons(neighbors):
    """List each undirected simple six-cycle once, oriented from its least address."""
    faces = []

    def extend(path):
        first, last = path[0], path[-1]
        if len(path) == 6:
            if first in neighbors[last] and path[1] < last:
                faces.append(tuple(path))
            return
        for peer in neighbors[last]:
            if peer > first and peer not in path:
                extend([*path, peer])

    for site in neighbors:
        extend([site])
    return sorted(faces)


def magnetic_class(gram, curl):
    """Use the exact return criterion for integer incidence with spectrum below 18."""
    if not np.any(curl):
        return CLASSES[0]
    if np.array_equal(gram @ curl, 9 * curl):
        return CLASSES[1]
    return CLASSES[2]


def chart(records, radius):
    sites = {site for site, ring in records["sites"] if ring <= radius}
    pairs = [g for g in records["gateways"] if g[0] in sites and g[1] in sites]
    neighbors = {site: set() for site in sites}
    strict = []
    for a, b, rank, first, second, outward in pairs:
        require(a < b and second == ((first & 240) | ((first & 3) << 2) | ((first >> 2) & 3)),
                "Unpaired contact word")
        require((rank is None) == (first >> 4 == 3) == (outward is None), "Incomplete gateway")
        if rank is None:
            continue
        neighbors[a].add(b)
        neighbors[b].add(a)
        if first >> 4 == 1:
            left, right = first & 3, second & 3
            require(sorted([left, right]) == [0, 2], "Invalid birth stocks")
            terms = repair_terms(SHARP_STOCKS[left], SHARP_STOCKS[right])
            outcomes = {term.flux for term in terms}
            require(outward in outcomes and max(outcomes) - min(outcomes) == 3, "Wrong native birth reading")
            strict.append((a, b, rank))

    faces = enrolled_hexagons(neighbors)
    incidence = defaultdict(list)
    for i, face in enumerate(faces):
        for a, b in zip(face, face[1:] + face[:1], strict=True):
            incidence[tuple(sorted((a, b)))].append((i, 1 if a < b else -1))
    gram = np.zeros((len(faces), len(faces)), dtype=int)
    for signs in incidence.values():
        require(len(signs) <= 2, "More than two selected faces share a seam")
        for i, sign in signs:
            for j, other_sign in signs:
                gram[i, j] += sign * other_sign
    require(len(faces) > 0 and max(abs(gram).sum(axis=1)) <= 12, "Uncertified spectral bound")

    def path_class(path):
        # Compare upper against lower at the first birth endpoint. Each directed
        # edge of the resulting charge difference carries one unit (three thirds).
        curl = np.zeros(len(faces), dtype=int)
        for a, b in zip(path, path[1:]):
            require(b in neighbors[a], "Path uses an unenrolled seam")
            for i, sign in incidence.get(tuple(sorted((a, b))), ()):
                curl[i] += sign if a < b else -sign
        return magnetic_class(gram, curl)

    samples = []
    totals = {name: Counter() for name in ("ordinary", "booked")}
    for a, b, rank in sorted(strict):
        ordinary = path_class((a, b))
        totals["ordinary"][ordinary] += 1
        bookings = []
        for donor, partner in ((a, b), (b, a)):
            for receiver in sorted(neighbors[donor] - {partner}):
                path = (receiver, a, b) if donor == a else (a, b, receiver)
                classification = path_class(path)
                bookings.append([donor, receiver, classification])
                totals["booked"][classification] += 1
        samples.append({"source": [a, b], "rank": rank, "ordinary": ordinary, "booked": bookings})
    return {"radius": radius, "owners": len(sites), "paired_gateways": len(pairs),
            "enrolled": sum(map(len, neighbors.values())) // 2, "hexagons": len(faces),
            "counts": {kind: {k: counts[k] for k in CLASSES} for kind, counts in totals.items()},
            "births": samples}


def report():
    raw = (HERE / "phase-aperture.json").read_bytes()
    require(sha256(raw).hexdigest() == APERTURE_SHA256, "Different Level 202 aperture")
    data = json.loads(raw)
    require(data["radius"] == 24 and data["center"] == 1557806886 and data["run"] == "level202-r7904",
            "Different camera domain")
    return {"aperture_sha256": APERTURE_SHA256, "panels": [chart(data, r) for r in (8, 24)]}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        require(matches(HERE / "phase-domain.json", result), "Different release classifications")
        print([panel["counts"] for panel in result["panels"]])
    else:
        print(json.dumps(result, indent=2))
