"""Build reusable sparse level-202 neighborhoods with certified native ports."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import resource
import sys
from time import perf_counter

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row28_level.level202_gateway import (
    check,
)
from ..dynamic_slice import Slice, read_protocol
from ..reader import peer
from ..sphere_slice import certified_gateways, neighborhood


LEVEL = 202
SCHEMA = "oph.mamenas-visser.lss202.topology.v1"
ARRAYS = ("address_suffixes", "distance", "neighbors", "reverse_slots", "ports")
CACHE_SIZE = 24_576


def payload_bytes(data):
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


def source_fingerprints():
    formation = Path(__file__).resolve().parent.parent
    return {
        name: sha256(path.read_bytes()).hexdigest()
        for name, path in {
            "geometry_checker": Path(check.__file__),
            "geometry_inputs": check.HERE / "inputs.json",
            "geometry_source_rules": check.HERE / "source_rules.py",
            "neighbor_rule": formation / "reader.py",
            "neighborhood_rule": formation / "sphere_slice.py",
            "topology_builder": Path(__file__),
        }.items()
    }


class GatewaySphere(check.Sphere):
    """The archived interval calculation with bounded geometry caches."""

    def __init__(self, cfg):
        data = json.loads((check.HERE / "inputs.json").read_bytes())
        check.verify_inputs(data)
        if (
            data["root_neighbors"] != cfg["root_neighbor"]
            or data["root_reverse_slots"] != cfg["root_reciprocal_slot"]
        ):
            raise ValueError(
                "Formation protocol and certified sphere root tables differ"
            )
        super().__init__(data)
        for name in ("peer", "center"):
            method = getattr(check.Sphere, name).__wrapped__.__get__(self)
            setattr(self, name, lru_cache(maxsize=CACHE_SIZE)(method))
        self.split = lru_cache(maxsize=CACHE_SIZE // 4)(self.split)
        self.triangle = lru_cache(maxsize=CACHE_SIZE)(self.triangle)
        factors = {}
        port_terms = []
        for port in self.vertices:
            terms = []
            for axis, component in enumerate(port):
                if component == check.ZERO:
                    continue
                negative = component[1] < 0
                magnitude = check.neg(component) if negative else component
                term = factors.setdefault((axis, magnitude), len(factors))
                terms.append((term, negative))
            port_terms.append(tuple(terms))
        self.score_factors = tuple(factors)
        self.port_terms = tuple(port_terms)

    def score_ports(self, direction):
        # The twelve labeled directions share signed components. Reuse their
        # interval products. Multiplication commutes with interval negation.
        products = [
            check.mult(direction[axis], magnitude)
            for axis, magnitude in self.score_factors
        ]
        return tuple(
            check.scalar_sum(
                [
                    check.neg(products[k]) if negative else products[k]
                    for k, negative in terms
                ]
            )
            for terms in self.port_terms
        )

    def split(self, level, face):
        corners = self.triangle(level, face)
        midpoints = tuple(
            check.unit(check.add(corners[j], corners[(j + 1) % 3])) for j in range(3)
        )
        return corners, midpoints

    def triangle(self, level, face):
        if level == 0:
            return tuple(self.vertices[j] for j in self.faces[face])
        parent, child = divmod(face, 4)
        corners, midpoints = self.split(level - 1, parent)
        if child == 3:
            return midpoints
        return corners[child], midpoints[child], midpoints[(child + 2) % 3]

    def score_intervals(self, owner):
        # Keep the checks and outward arithmetic of the archived assignment.
        corners = self.triangle(LEVEL, owner)
        a, b, c = corners
        orient = check.dot(a, check.cross(check.sub(b, a), check.sub(c, a)))
        check.need(orient[0] > 0, "refined triangle orientation or precision")
        n = self.center(LEVEL, owner)
        lo, hi = n[2]
        abs_lo = min(abs(lo), abs(hi)) if lo * hi > 0 else 0
        abs_hi = max(abs(lo), abs(hi))
        if 10 * abs_lo > 9 * check.S:
            ref = (check.ONE, check.ZERO, check.ZERO)
        elif 10 * abs_hi <= 9 * check.S:
            ref = (check.ZERO, check.ZERO, check.ONE)
        else:
            raise ValueError("tangent frame threshold unresolved")

        tx = check.unit(check.cross(ref, n))
        ty = check.cross(n, tx)
        scores = []
        for slot in range(3):
            other, back = self.peer(LEVEL, owner, slot)
            check.need(
                self.peer(LEVEL, other, back) == (owner, slot),
                "reciprocal gateway slot",
            )
            other_corners = self.triangle(LEVEL, other)
            for left, right in (
                (corners[slot], other_corners[(back + 1) % 3]),
                (corners[(slot + 1) % 3], other_corners[back]),
            ):
                check.need(
                    all(
                        max(x[0], y[0]) <= min(x[1], y[1]) for x, y in zip(left, right)
                    ),
                    "shared mesh corners",
                )
            delta = check.sub(self.center(LEVEL, other), n)
            size = check.norm(delta)
            unit_delta = tuple(check.divided(t, size) for t in delta)
            radial = check.neg(check.half(size))
            direct = check.dot(unit_delta, n)
            radial = max(radial[0], direct[0]), min(radial[1], direct[1])
            check.need(
                radial[0] <= radial[1] < 0, "signed radial component inconsistent"
            )
            direction = check.dot(unit_delta, tx), check.dot(unit_delta, ty), radial
            scores.append(self.score_ports(direction))
        return scores


def prove_ports(scores):
    """Return the unique labeled assignment and a positive lower gap."""
    # Independent row maxima also maximize the constrained sum if distinct.
    labels = tuple(max(range(12), key=lambda k: row[k][0]) for row in scores)
    if len(set(labels)) == 3:
        margins = [
            row[label][0] - max(hi for k, (_, hi) in enumerate(row) if k != label)
            for row, label in zip(scores, labels, strict=True)
        ]
        # Keep the original summed-interval barrier, including uncertainty
        # even on rows with unchanged labels. Relax distinctness to bound
        # competing triples only when each row has a strict winner.
        if min(margins) > 0:
            width = [
                row[label][1] - row[label][0] for row, label in zip(scores, labels)
            ]
            gap = min(gain + w for gain, w in zip(margins, width)) - sum(width)
            if gap > 0:
                return labels, gap

    # At most two labels are forbidden in any unconstrained row, so an
    # optimal distinct-port sum exists using only its three largest weights.
    lower = [
        sorted(range(12), key=lambda k: row[k][0], reverse=True)[:3] for row in scores
    ]
    upper = [
        sorted(range(12), key=lambda k: row[k][1], reverse=True)[:3] for row in scores
    ]
    a, b, c = scores
    best, i, j, k = max(
        (a[i][0] + b[j][0] + c[k][0], i, j, k)
        for i in lower[0]
        for j in lower[1]
        for k in lower[2]
        if i != j and i != k and j != k
    )
    labels = (i, j, k)

    # Every competitor changes at least one row. Fix that row to each
    # alternative label and find the highest upper bound for the other two.
    competitor = max(
        scores[row][port][1] + scores[left][p][1] + scores[right][q][1]
        for row, left, right in ((0, 1, 2), (1, 0, 2), (2, 0, 1))
        for port in range(12)
        if port != labels[row]
        for p in upper[left]
        if p != port
        for q in upper[right]
        if q != port and q != p
    )
    gap = best - competitor
    if gap <= 0:
        raise ArithmeticError("Unresolved distinct-port optimum")
    return labels, gap


def certify_shard(task):
    cfg, positions, owners = task
    sphere = GatewaySphere(cfg)
    ports = np.empty((len(owners), 3), dtype=np.uint8)
    min_gap = None
    for j, owner in enumerate(owners):
        try:
            labels, gap = prove_ports(sphere.score_intervals(owner))
        except (ArithmeticError, ValueError) as exc:
            raise ArithmeticError(
                f"Unresolved level-202 gateway at owner {owner}"
            ) from exc
        ports[j] = labels
        if min_gap is None or gap < min_gap:
            min_gap = gap
    return positions, ports, min_gap


@dataclass
class Topology:
    meta: dict
    address_suffixes: np.ndarray
    distance: np.ndarray
    neighbors: np.ndarray
    reverse_slots: np.ndarray
    ports: np.ndarray

    @property
    def owners(self):
        base = int(self.meta["address_base"])
        return tuple(base + int.from_bytes(row, "big") for row in self.address_suffixes)

    def digest(self):
        result = sha256(payload_bytes(self.meta))
        for name in ARRAYS:
            row = getattr(self, name)
            result.update(payload_bytes((name, row.dtype.str, row.shape)))
            result.update(memoryview(row).cast("B"))
        return result.hexdigest()

    def check_graph(self):
        if (
            self.meta["level"] != LEVEL
            or self.meta["score_gap_scale_bits"] != check.BITS
            or int(self.meta["minimum_score_gap"]) <= 0
        ):
            raise ValueError("Missing level-202 gateway margin certificate")
        n = len(self.distance)
        arrays = {
            "distance": ((n,), "<i4"),
            "neighbors": ((n, 3), "<i4"),
            "reverse_slots": ((n, 3), "|u1"),
            "ports": ((n, 3), "|u1"),
        }
        if (
            self.address_suffixes.ndim != 2
            or not 1 <= self.address_suffixes.shape[1] <= 52
        ):
            raise ValueError("Invalid level-202 owner address width")
        arrays["address_suffixes"] = ((n, self.address_suffixes.shape[1]), "|u1")
        for name, (shape, dtype) in arrays.items():
            row = getattr(self, name)
            if row.shape != shape or row.dtype.str != dtype:
                raise ValueError(f"Invalid topology array {name}")
        if np.any(self.ports > 11) or np.any(self.reverse_slots > 2):
            raise ValueError("Invalid native port or reciprocal slot")
        if np.any(np.diff(np.sort(self.ports, axis=1), axis=1) == 0):
            raise ValueError("Native port labels fail distinctness")

        if np.any(self.neighbors < -1) or np.any(self.neighbors >= n):
            raise ValueError("Neighbor index outside topology")
        owners = self.owners
        center = int(self.meta["center"])
        radius = self.meta["radius"]
        if (
            not 0 <= radius < 2**31
            or not owners
            or not 0 <= owners[0] <= owners[-1] < 20 * 4**LEVEL
            or any(a >= b for a, b in zip(owners, owners[1:]))
            or np.any(self.distance < 0)
            or np.any(self.distance > radius)
            or np.count_nonzero(self.distance == 0) != 1
            or owners[int(np.argmin(self.distance))] != center
        ):
            raise ValueError("Invalid owner addresses or ring distances")

        a, slot = np.nonzero(self.neighbors >= 0)
        b = self.neighbors[a, slot]
        back = self.reverse_slots[a, slot]
        if (
            np.any(self.neighbors[b, back] != a)
            or np.any(self.reverse_slots[b, back] != slot)
            or np.any(a == b)
            or np.any(np.abs(self.distance[a] - self.distance[b]) > 1)
        ):
            raise ValueError("Invalid reciprocal link or ring neighbor")
        if np.any((self.neighbors == -1) & (self.distance[:, None] != radius)):
            raise ValueError("Interior owner has a missing link")
        toward_center = np.zeros(n, dtype=bool)
        toward_center[a[self.distance[b] < self.distance[a]]] = True
        if np.any((self.distance != 0) & ~toward_center):
            raise ValueError("Owner lacks a path to the center")

    def save(self, path):
        with path.open("wb") as out:
            np.savez_compressed(
                out,
                metadata=np.frombuffer(payload_bytes(self.meta), dtype=np.uint8),
                digest=np.array(self.digest()),
                **{name: getattr(self, name) for name in ARRAYS},
            )

    @classmethod
    def load(cls, path):
        with np.load(path, allow_pickle=False) as src:
            result = cls(
                json.loads(src["metadata"].tobytes()),
                **{name: src[name] for name in ARRAYS},
            )
            if (
                result.meta["schema"] != SCHEMA
                or result.digest() != src["digest"].item()
            ):
                raise ValueError("Topology packet schema or digest differs")
        result.check_graph()
        return result

    def as_slice(self):
        # The original layout orders links by owner and slot within each
        # ordered native port pair. Preserve that order for evolution audits.
        a, slot = np.nonzero(self.neighbors > np.arange(len(self.distance))[:, None])
        b = self.neighbors[a, slot]
        back = self.reverse_slots[a, slot]
        groups = self.ports[a, slot] * 12 + self.ports[b, back]
        rows = np.vstack((a, slot, b, back)).astype(np.int32)
        order = np.argsort(groups, kind="stable")
        counts = np.bincount(groups, minlength=144)
        offset = 0
        links = {}
        for group, count in enumerate(counts):
            if count:
                links[divmod(group, 12)] = rows[:, order[offset : offset + count]]
                offset += count
        return Slice(self.owners, self.distance, self.meta["radius"], links)


def build_topology(cfg, center, radius, *, workers=1, previous=None):
    """Prepare a certified radius ball, optionally reusing the preceding ball."""
    if not 0 <= radius < 2**31 or workers < 1:
        raise ValueError(
            "Use a nonnegative signed 32-bit radius and positive worker count"
        )
    cfg_digest = sha256(payload_bytes(cfg)).hexdigest()
    sources = source_fingerprints()
    if previous is not None:
        previous.check_graph()
        if (
            int(previous.meta["center"]) != center
            or previous.meta["radius"] > radius
            or previous.meta["protocol"] != cfg_digest
            or previous.meta["sources"] != sources
        ):
            raise ValueError(
                "Previous packet must match the center and sources and be within the requested radius"
            )

    start = perf_counter()
    rings = neighborhood(cfg, LEVEL, center, radius)
    owners = tuple(sorted(rings))
    if len(owners) >= 2**31:
        raise ValueError("Topology exceeds signed 32-bit index space")
    index = {owner: i for i, owner in enumerate(owners)}
    spans = (owners[0] ^ owners[-1]).bit_length()
    width = max(1, (spans + 7) // 8)
    base = (owners[0] >> (8 * width)) << (8 * width)
    suffixes = b"".join((owner - base).to_bytes(width, "big") for owner in owners)
    address_suffixes = np.frombuffer(suffixes, dtype=np.uint8).reshape(-1, width)
    distance = np.fromiter((rings[owner] for owner in owners), dtype="<i4")
    neighbors = np.empty((len(owners), 3), dtype="<i4")
    reverse = np.empty((len(owners), 3), dtype=np.uint8)
    for i, owner in enumerate(owners):
        for slot in range(3):
            other, back = peer(cfg, LEVEL, owner, slot)
            neighbors[i, slot] = index.get(other, -1)
            reverse[i, slot] = back
    graph_seconds = perf_counter() - start

    ports = np.empty((len(owners), 3), dtype=np.uint8)
    needed = np.ones(len(owners), dtype=bool)
    min_gap = None
    if previous is not None:
        positions = np.fromiter(
            (index[owner] for owner in previous.owners), dtype=np.int32
        )
        needed[positions] = False
        ports[positions] = previous.ports
        min_gap = int(previous.meta["minimum_score_gap"])
    positions = np.flatnonzero(needed)
    geometry_start = perf_counter()

    def put(result):
        nonlocal min_gap
        pos, labels, gap = result
        ports[pos] = labels
        if min_gap is None or gap < min_gap:
            min_gap = gap

    if len(positions) and workers == 1:
        put(certify_shard((cfg, positions, tuple(owners[i] for i in positions))))
    elif len(positions):
        tasks = (
            (cfg, pos, tuple(owners[i] for i in pos))
            for pos in np.array_split(positions, min(workers, len(positions)))
        )
        with ProcessPoolExecutor(max_workers=workers) as pool:
            for result in pool.map(certify_shard, tasks):
                put(result)
    geometry_seconds = perf_counter() - geometry_start

    result = Topology(
        {
            "schema": SCHEMA,
            "level": LEVEL,
            "center": str(center),
            "radius": radius,
            "address_base": str(base),
            "protocol": cfg_digest,
            "sources": sources,
            "score_gap_scale_bits": check.BITS,
            "minimum_score_gap": str(min_gap),
        },
        address_suffixes,
        distance,
        neighbors,
        reverse,
        ports,
    )
    result.check_graph()
    sizes = {name: getattr(result, name).nbytes for name in ARRAYS}
    info = {
        "owners": len(owners),
        "edges": int(np.count_nonzero(neighbors >= 0)) // 2,
        "workers": workers,
        "new_certificates": len(positions),
        "reused_certificates": len(owners) - len(positions),
        "graph_seconds": graph_seconds,
        "certification_seconds": geometry_seconds,
        "total_seconds": perf_counter() - start,
        "uncompressed_array_bytes": sizes,
        "minimum_score_gap_lower_binary_exponent": min_gap.bit_length()
        - 1
        - check.BITS,
        "peak_rss_bytes_self": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "peak_rss_bytes_children": resource.getrusage(
            resource.RUSAGE_CHILDREN
        ).ru_maxrss,
        "digest": result.digest(),
    }
    # Darwin reports bytes. Linux reports KiB.
    if sys.platform != "darwin":
        for field in ("peak_rss_bytes_self", "peak_rss_bytes_children"):
            info[field] *= 1024
    return result, info


def compare_reference(cfg, topology, *, count):
    gate = certified_gateways(cfg, LEVEL)
    owners = topology.owners
    if not 1 <= count <= len(owners):
        raise ValueError("Comparison count must be within the topology")
    for i in np.linspace(0, len(owners) - 1, count, dtype=int):
        owner = owners[i]
        if tuple(topology.ports[i]) != gate(owner):
            raise ArithmeticError(f"Archived gateway assignment differs at {owner}")
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("center", type=int)
    parser.add_argument("radius", type=int)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--extend", type=Path)
    parser.add_argument("--compare-reference", type=int, default=0)
    args = parser.parse_args()
    cfg = read_protocol(args.protocol)
    previous = None if args.extend is None else Topology.load(args.extend)
    topology, info = build_topology(
        cfg, args.center, args.radius, workers=args.workers, previous=previous
    )
    if args.compare_reference:
        start = perf_counter()
        info["archived_certificates_compared"] = compare_reference(
            cfg, topology, count=args.compare_reference
        )
        info["reference_comparison_seconds"] = perf_counter() - start
    topology.save(args.output)
    info["archive_bytes"] = args.output.stat().st_size
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()
