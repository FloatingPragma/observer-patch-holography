"""Reconstruct the primary two-sweep observer records at a single native address."""

import argparse
from functools import cache
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv
from .reader import peer, row
from .reference import BASE, EFFECT, SCALE, X, Y, operators, word


def legacy_gateways(cfg, boards, bigboard, level):
    """Use the archive's floating-point gateway convention at low levels."""
    vertices, faces, neighbors, reciprocal = bigboard._level0()
    if (
        cfg["root_neighbor"] != neighbors.tolist()
        or cfg["root_reciprocal_slot"] != reciprocal.tolist()
    ):
        raise ValueError("Formation protocol and geometric root tables differ")

    @cache
    def triangle(depth, owner):
        if depth == 0:
            return vertices[faces[owner]]
        parent, child = divmod(owner, 4)
        v = triangle(depth - 1, parent)
        mid = v + v[[1, 2, 0]]
        mid /= np.sqrt(np.einsum("ij,ij->i", mid, mid))[:, None]
        chosen = (
            mid
            if child == 3
            else np.stack([v[child], mid[child], mid[(child - 1) % 3]])
        )
        return boards._clean(boards._clean(chosen))

    @cache
    def centre(owner):
        v = triangle(level, owner).sum(axis=0)
        return v / np.linalg.norm(v)

    @cache
    def gateways(owner):
        neighbors = [peer(cfg, level, owner, slot)[0] for slot in range(3)]
        points = np.stack([centre(address) for address in (owner, *neighbors)])
        scores = bigboard._scores(points, np.array([[1, 2, 3]]), 0, 1)
        rounded = scores.astype(np.float32)
        ports = rounded.argmax(axis=1)
        if len(set(ports)) != 3 or bigboard._fragile(scores, rounded, ports):
            raise ArithmeticError(f"Ambiguous sampled gateways at owner {owner}")
        return tuple(map(int, ports))

    return gateways, centre


def replay_records(cfg, level, cells, gateways, word_at=word):
    """Replay the union of the two-sweep dependency neighborhoods of cells."""
    seed = BASE + level
    initial = (np.outer(X, X), np.outer(Y, Y))
    first_owners = set()

    def draw(seed, owner, tag, probability):
        return (word_at(seed, owner, tag) >> 11) / SCALE < np.clip(probability, 0, 1)

    def book(a, b, p, q, owner, tag):
        negative = int(draw(seed, owner, tag, (1 - np.trace(a @ b).real) / 2))
        op = operators(p, q, negative)
        return mv.channel(op, a), mv.channel(op, b), negative

    @cache
    def inside(owner, sweep):
        if sweep == 1:
            first_owners.add(owner)
            sectors = word_at(seed, owner, 0) & 4095
            states = [initial[(sectors >> p) & 1] for p in range(12)]
            seams = enumerate(mv.LABELLING)
            sign_tag, click_tag = 1, 32
            record = sectors.to_bytes(2, "little")
        else:
            states = list(inside(owner, 1)[0])
            for slot, port in enumerate(gateways(owner)):
                states[port], _ = outside(owner, slot, 1)
            seams = reversed(tuple(enumerate(mv.LABELLING)))
            sign_tag, click_tag = 192, 224
            record = b""

        signs = clicks = 0
        for index, (p, q) in seams:
            states[p], states[q], negative = book(
                states[p], states[q], p, q, owner, sign_tag + index
            )
            signs |= negative << index
        for p, state in enumerate(states):
            probability = mv.probability(state, EFFECT)
            for lab in range(2):
                hit = int(draw(seed, owner, click_tag + 16 * lab + p, probability))
                clicks |= hit << (12 * lab + p)
        return states, record + signs.to_bytes(4, "little") + clicks.to_bytes(
            3, "little"
        )

    def outside(owner, slot, sweep):
        other, back = peer(cfg, level, owner, slot)
        if owner < other:
            return exchange(owner, slot, other, back, sweep)[0]
        return exchange(other, back, owner, slot, sweep)[1]

    @cache
    def exchange(owner, slot, other, back, sweep):
        p, q = gateways(owner)[slot], gateways(other)[back]
        a, b = inside(owner, sweep)[0][p], inside(other, sweep)[0][q]
        sign_tag, click_tag = (80, 112) if sweep == 1 else (272, 304)
        signs = clicks_a = clicks_b = 0
        for visit in range(4):
            a, b, negative = book(a, b, p, q, owner, sign_tag + 4 * slot + visit)
            signs |= negative << visit
            if visit in (0, 3):
                offset = 0 if visit == 0 else 2
                prob_a = mv.probability(a, EFFECT)
                prob_b = mv.probability(b, EFFECT)
                for lab in range(2):
                    hit_a = int(
                        draw(seed, owner, click_tag + 4 * slot + offset + lab, prob_a)
                    )
                    hit_b = int(
                        draw(seed, other, click_tag + 4 * back + offset + lab, prob_b)
                    )
                    clicks_a |= hit_a << (4 + offset + lab)
                    clicks_b |= hit_b << (4 + offset + lab)
        return (a, signs | clicks_a), (b, signs | clicks_b)

    records = {}
    for cell in cells:
        links = [peer(cfg, level, cell, j) for j in range(3)]
        records[cell] = {
            "gates": bytes(
                p | (gateways(other)[back] << 4)
                for p, (other, back) in zip(gateways(cell), links, strict=True)
            ),
            "internal": inside(cell, 1)[1],
            "external": bytes(outside(cell, j, 1)[1] for j in range(3)),
            "internal2": inside(cell, 2)[1],
            "external2": bytes(outside(cell, j, 2)[1] for j in range(3)),
        }
    return records, len(first_owners)


def replay(cfg, boards, bigboard, level, cell):
    """Return the five archive rows and the sizes of their dependency sets."""
    if not 0 <= level <= 14 or not 0 <= cell < 20 * 4**level:
        raise ValueError("Address outside the supported sphere levels 0–14")
    gateways, centre = legacy_gateways(cfg, boards, bigboard, level)
    records, first_owners = replay_records(cfg, level, (cell,), gateways)
    return records[cell], {
        "first_sweep_owners": first_owners,
        "triangle_centres": centre.cache_info().currsize,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Folder containing protocol.json")
    parser.add_argument("level", type=int, choices=range(15))
    parser.add_argument("cells", type=int, nargs="*")
    parser.add_argument("--sim", type=Path, required=True)
    parser.add_argument("--compare-archive", action="store_true")
    parser.add_argument(
        "--spread", action="store_true", help="Sample all 20 root faces"
    )
    args = parser.parse_args()
    if not (args.cells or args.spread):
        parser.error("Supply at least one cell address or --spread")
    sys.path.insert(0, str(args.sim.resolve()))
    from oph_model_sim import bigboard, boards

    cfg = json.loads((args.folder / "protocol.json").read_text())
    addresses = set(args.cells)
    if args.spread:
        width = 4**args.level
        for face in range(20):
            offsets = [0, width - 1, width // 2]
            offsets.extend(word(73219, face, j) % width for j in range(4))
            addresses.update(face * width + offset for offset in offsets)
    results = []
    for cell in sorted(addresses):
        records, size = replay(cfg, boards, bigboard, args.level, cell)
        if args.compare_archive:
            for kind, data in records.items():
                if row(args.folder, args.level, cell, kind, len(data)) != data:
                    raise ValueError(
                        f"Archive mismatch at L{args.level} owner {cell}, {kind}"
                    )
        results.append(
            {
                "cell": cell,
                **size,
                "archive_match": True if args.compare_archive else None,
                "record_hex": {kind: data.hex() for kind, data in records.items()},
            }
        )
    print(json.dumps({"level": args.level, "records": results}, indent=2))


if __name__ == "__main__":
    main()
