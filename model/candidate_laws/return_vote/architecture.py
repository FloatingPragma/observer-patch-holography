"""Finite A1 checks on the two Return Vote federations. See ARCHITECTURE.md."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
import gzip
import json

import numpy as np

from ...executable_model import carrier
from . import frames, law
from .run import RECORDS, SEEDS, calibration
from .screen import screens

BOOKS = {
    (20, 23123001): "38a79dd5600495c042b3feded4f6cf054917632c28be058723400e41b810a7ab",
    (20, 23123002): "ac24a9fe40d4896199080c4ec6d59dd77c7032b926d3766dacb9d4f32c03464c",
    (80, 23123001): "5e6b999e665a1e3059752348c3d3ee1848fd008ff9f25bae13abbba8cfb363b1",
    (80, 23123002): "bc2a62eb47eb2e6794b0632f9e5ea1291d93275b61712fc8da501e016d2e6a80",
}


def checkpoint(log, count):
    """Reconstruct the local book after count nonempty additions."""
    if not 0 <= count <= len(log):
        raise ValueError("Checkpoint outside this local journal")
    return law.read(log[:count])


def _faces(items):
    for n in range(1, len(items) + 1):
        for row in combinations(items, n):
            yield frozenset(row)


def _oriented_flags(triangles):
    """Integer fundamental chain in vertex, edge, triangle order."""
    chain = {}
    for a, b, c in triangles:
        for i, j, k in permutations((a, b, c)):
            flag = (frozenset([i]), frozenset([i, j]), frozenset([i, j, k]))
            assert flag not in chain
            chain[flag] = 1 if (i, j) in ((a, b), (b, c), (c, a)) else -1
    return chain


def _cycle(chain):
    boundary = Counter()
    counts = Counter()
    for (a, b, c), sign in chain.items():
        for e, s in (((a, b), 1), ((b, c), 1), ((a, c), -1)):
            boundary[e] += sign * s
            counts[e] += 1
    assert set(counts.values()) == {2} and set(boundary.values()) == {0}


@dataclass
class Bridge:
    mesh: tuple
    desk: dict
    gateway: dict  # (home, local port) -> neighbour on its external seam
    star: dict  # support face -> all homes containing it
    common: dict  # nerve simplex -> common support face
    flags: dict
    counts: dict

    def coarsen(self, family):
        """From a fine overlap to the parents of its full star, keeping source incidence."""
        if self.mesh[0]["level"] != 1:
            raise ValueError("Expected the 80-home bridge")
        face = self.common.get(frozenset(family))
        if not face:
            raise ValueError("Expected a nonempty family sharing a corner")
        return frozenset(h // 4 for h in self.star[face])


def readback(data, home, port, book):
    """Expose the addressed portion of a checkpoint shared across this gateway."""
    if port not in frames.ports:
        raise ValueError("Unknown port")
    neighbour = data.gateway.get((home, port))
    if neighbour is None:
        return {}
    shared = data.common[frozenset((home, neighbour))]
    return {k: slots for k, slots in book.items() if k[0] in shared}


def seams(mesh, desk, native):
    """Check native edges before identifying their two typed endpoint addresses."""
    meta, adj, charts, at, sides, addresses = mesh
    assert native.cells == len(at) and native.n == 12 * len(at)
    inside = Counter()
    links = {}
    expected = Counter((h, i, j) for h in at for i, j in carrier.CELL_SEAMS)
    for x, y in native.seams:
        g, i = divmod(x, 12)
        h, j = divmod(y, 12)
        if g == h:
            inside[g, i, j] += 1
        else:
            assert (g, h) not in links and (h, g) not in links
            links[g, h], links[h, g] = i, j
    assert inside == expected, "Internal seam mismatch"
    assert set(links) == {(g, h) for g in adj for h in adj[g]}
    assert set(links) == set(desk.values()) and len(desk) == len(links)
    assert set(addresses) == set(desk) and set(addresses.values()) == set(sides)
    for key, (g, h) in desk.items():
        a, b = addresses[key]
        assert key[0] == a and (sides[a, b], sides[b, a]) == (g, h)
        assert set(at[g]) & set(at[h]) == {a, b}
    for g, t in at.items():
        gateways = {links[g, h] for h in adj[g]}
        assert len(gateways) == len(adj[g]) == 3
        for a in t:
            (away,) = (h for h in adj[g] if a not in at[h])
            p = links[g, away]
            assert charts[g, a] == frames.frame(p, tuple(sorted(gateways - {p}))), (
                "Gateway mismatch"
            )
            assert charts[g, a] in frames.turns
    assert meta["orientation_checks"] == len(at)
    return {(g, p): h for (g, h), p in links.items()}


def bridge(screen, previous=None):
    mesh, desk = law.issue(screen, previous)
    meta, adj, charts, at, _, _ = mesh
    native = carrier.federation(meta["level"])
    gateway = seams(mesh, desk, native)
    external = len(gateway) // 2
    inner = len(native.seams) - external
    # Independent orientation check in the exact stored binary coordinates.
    path = carrier.HERE / "carriers" / f"FEDERATION_LEVEL{meta['level']}.npz"
    with np.load(path, allow_pickle=False) as file:
        centers = [
            tuple(Fraction(float(v)) for v in xyz) for xyz in file["cell_centers"]
        ]
    for a, b, c in at.values():
        assert _det(*(centers[mesh[4][i, j]] for i, j in ((b, a), (c, b), (a, c)))) > 0
    # Start at native short circuits. Every common family lies in such a star.
    stars = {frozenset(t) for t in meta["physical_cycles"]}
    nerve = {s for homes in stars for s in _faces(homes)}
    # Recover each home's source patch from the issued contact addresses.
    patches = {h: frozenset(k[0] for k, pair in desk.items() if h in pair) for h in at}
    assert all(patches[h] == frozenset(at[h]) for h in at)
    common = {s: frozenset.intersection(*(patches[h] for h in s)) for s in nerve}
    support = {f for t in patches.values() for f in _faces(t)}
    star = {
        f: frozenset(h for h, t in patches.items() if f.issubset(t)) for f in support
    }
    assert stars == {star[f] for f in support if len(f) == 1}
    assert all(common[star[f]] == f for f in support)
    for s, f in common.items():
        assert s <= star[f]
        if len(s) > 1:
            assert all(f <= common[s - {h}] for h in s)
    assert all(
        common[frozenset((g, h))] == frozenset(at[g]).intersection(at[h])
        and len(common[frozenset((g, h))]) == 2
        for g, h in desk.values()
    )
    flags = _oriented_flags(at.values())
    lifted = {tuple(star[f] for f in flag): sign for flag, sign in flags.items()}
    _cycle(flags)
    _cycle(lifted)
    assert {tuple(common[s] for s in flag): n for flag, n in lifted.items()} == flags
    assert len(flags) == len(lifted) == 6 * len(at)
    # Distinct entries detect every permutation, including the fixed scalar.
    sentinel = (tuple(range(13)), tuple(range(13, 26)))
    triples = 0
    for s, f in common.items():
        if len(s) == 3:
            (a,) = f
            for i, j, k in permutations(s):
                x, y, z = (charts[h, a] for h in (i, j, k))
                via = law.rechart(law.rechart(sentinel, x, y), y, z)
                assert via == law.rechart(sentinel, x, z)
                triples += 1
    counts = dict(
        homes=len(adj),
        inner=inner,
        external=external,
        corners=len(stars),
        nerve=len(nerve),
        flags=len(flags),
        ordered_triples=triples,
    )
    return Bridge(mesh, desk, gateway, star, common, flags, counts)


def _det(a, b, c):
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def refinement(old, new):
    coarse, fine = old.mesh[3], new.mesh[3]
    assert set(coarse) == {h // 4 for h in fine}
    assert set(coarse.values()) == set(frames.faces)
    # Recover the midpoint dictionary by incidence with old vertices.
    vertices = {a for t in coarse.values() for a in t}
    carriers = {v: frozenset([v]) for v in vertices}
    for (v,) in (tuple(f) for f in new.star if len(f) == 1 and not f <= vertices):
        edge = frozenset(a for a in vertices if frozenset([v, a]) in new.star)
        assert len(edge) == 2 and edge in old.star
        carriers[v] = edge
    assert Counter(carriers.values()) == Counter(f for f in old.star if len(f) < 3)
    project = {f: frozenset().union(*(carriers[v] for v in f)) for f in new.star}
    for h, t in fine.items():
        assert project[frozenset(t)] == frozenset(coarse[h // 4])
    for key, authors in old.desk.items():
        assert tuple(h // 4 for h in new.desk[key]) == authors
        a, b = old.mesh[5][key]
        i, j = new.mesh[5][key]
        assert i == a and carriers[j] == frozenset([a, b])

    def parents(s):
        return frozenset(h // 4 for h in s)

    # The intersection of a listed subset may be smaller than the parents'
    # intersection. First take all homes at that fine face.
    naive_errors = 0
    for s, f in new.common.items():
        p = new.coarsen(s)
        assert p == old.star[project[f]] and old.common[p] == project[f]
        naive_errors += old.common[parents(s)] != project[f]

    # Every surviving flag pushes forward with its integer orientation.
    push = Counter()
    # The geometric subdivision partitions each old flag into four new ones.
    subdivision = Counter()
    for flag, sign in new.flags.items():
        image = tuple(project[f] for f in flag)
        if len(set(image)) == 3:
            push[image] += sign
        (home,) = new.star[flag[-1]]
        triangle = coarse[home // 4]
        # Barycentric coordinates with denominator 12. Each fine vertex is
        # an old vertex or an edge midpoint. Each flag point is a barycenter.
        coords = [
            [
                sum(12 // (len(f) * len(carriers[v])) for v in f if a in carriers[v])
                for a in triangle
            ]
            for f in flag
        ]
        assert all(sum(row) == 12 for row in coords)
        assert sign * _det(*coords) == 72  # 12^3 / 24
        (order,) = (
            (i, j, k)
            for i, j, k in permutations(range(3))
            if all(row[i] >= row[j] >= row[k] for row in coords)
        )
        subdivision[
            tuple(frozenset(triangle[j] for j in order[:n]) for n in (1, 2, 3))
        ] += 1
    assert dict(push) == old.flags
    assert subdivision == Counter({flag: 4 for flag in old.flags})
    return dict(
        naive_errors=naive_errors,
        surviving_flags=sum(map(abs, push.values())),
        inherited_addresses=len(old.desk),
    )


def archive_check(data, seed):
    size = data.counts["homes"]
    content = gzip.decompress((RECORDS / f"free{size}_{seed}.json.gz").read_bytes())
    assert sha256(content).hexdigest() == BOOKS[size, seed]
    doc = json.loads(content)
    code = calibration()
    slots = [tuple(tuple(map(tuple, word)) for word in pair) for pair in doc["slots"]]
    assert all(a == b and a in code for a, b in slots)
    assert set(map(int, doc["journal"])) == set(data.mesh[3])
    final = None
    local = {}
    count = 0
    for home, raw in doc["journal"].items():
        h = int(home)
        log = []
        for wave, page in raw:
            delta = {tuple(k): slots[i] for k, i in page}
            assert len(delta) == len(page) > 0
            log.append((wave, delta))
        book = {}
        # Independently identify each side by the two native home triangles.
        # Later exports must never leak onto an unrelated gateway.
        sides = {}
        for p in frames.ports:
            other = data.gateway.get((h, p))
            if other is not None:
                sides[p] = set(data.mesh[3][h]) & set(data.mesh[3][other])
                assert len(sides[p]) == 2
        for n in range(len(log) + 1):
            if n:
                _, delta = log[n - 1]
                assert book.keys().isdisjoint(delta)
                book.update(delta)
                count += 1
            current = checkpoint(log, n)
            assert current == book
            for p in frames.ports:
                expected = (
                    {k: v for k, v in book.items() if k[0] in sides[p]}
                    if p in sides
                    else {}
                )
                assert readback(data, h, p, current) == expected, "Port readback mismatch"
        assert set(log[0][1]) == {k for k, pair in data.desk.items() if h in pair}
        assert [wave for wave, _ in log[:3]] == [0, 1, 2]
        local[h] = checkpoint(log, 3)
        assert set(local[h]) == {k for k in data.desk if k[0] in data.mesh[3][h]}
        assert set(book) == set(data.desk)
        if final is None:
            final = book
        assert final == book
    for (g, p), h in data.gateway.items():
        page = readback(data, g, p, local[g])
        assert page.keys() == local[g].keys() & local[h].keys()
        assert all(local[h][k] == slots for k, slots in page.items())
    for family, face in data.common.items():
        shared = set.intersection(*(set(local[h]) for h in family))
        assert shared == {k for k in data.desk if k[0] in face}
    return count


def check():
    levels = screens()
    old = bridge(next(levels))
    new = bridge(next(levels), old.desk)
    return dict(
        levels=[data.counts for data in (old, new)],
        refinement=refinement(old, new),
        checkpoints=[
            archive_check(data, seed) for data in (old, new) for seed in SEEDS
        ],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the architecture checks")
    print(json.dumps(check(), indent=2))
