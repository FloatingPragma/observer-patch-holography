"""Run the aligned eight-shot Mamenas–Visser formation on a shrinking neighborhood."""

import argparse
from dataclasses import dataclass
from functools import cache
from hashlib import sha256, shake_256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import carrier
from .reader import peer
from .reference import BASE, SCALE, X, Y, operators, word
from .sphere_slice import LAST_LEGACY_LEVEL, certified_gateways, neighborhood, wide_word

SCHEME = "oph/mamenas-visser/aligned-eight-shot/v1"
INTERNAL, EXTERNAL, READER = range(3)
SHOTS = 8
ARMS = ("native", "pinch", "blank")


def read_protocol(path):
    payload = path.read_bytes()
    expected = json.loads(Path(__file__).with_name("manifest.json").read_bytes())
    if sha256(payload).hexdigest() != expected["files"]["protocol.json"]["sha256"]:
        raise ValueError("Protocol differs from the registered formation archive")
    return json.loads(payload)


def wide_draws(level):
    prefix = SCHEME.encode() + b"\0" + (BASE + 100 + level).to_bytes(8, "big")

    def draw(sweep, family, slot, owners, count):
        head = prefix + sweep.to_bytes(4, "big") + bytes((family, slot))
        data = b"".join(
            shake_256(head + owner.to_bytes(52, "big")).digest(8 * count)
            for owner in owners
        )
        return ((np.frombuffer(data, ">u8") >> 11) / SCALE).reshape(len(owners), count)

    return draw


def archived_gateways(cfg, level, board):
    by_port = {}
    for a, b in board.external:
        owner_a, p = divmod(int(a), 12)
        owner_b, q = divmod(int(b), 12)
        by_port[owner_a, owner_b] = p
        by_port[owner_b, owner_a] = q

    def gateways(owner):
        return tuple(by_port[owner, peer(cfg, level, owner, j)[0]] for j in range(3))

    return gateways


@dataclass
class Slice:
    owners: tuple[int, ...]
    distance: np.ndarray
    radius: int
    # For each ordered port pair store the two row indices and reciprocal slots.
    links: dict[tuple[int, int], np.ndarray]


def build_slice(cfg, level, center, radius, gateways):
    rings = neighborhood(cfg, level, center, radius)
    owners = tuple(sorted(rings))
    index = {owner: i for i, owner in enumerate(owners)}
    links = {}
    for owner in owners:
        for slot in range(3):
            other, back = peer(cfg, level, owner, slot)
            if other <= owner or other not in index:
                continue
            if peer(cfg, level, other, back) != (owner, slot):
                raise ValueError(f"Broken reciprocal link at {owner}:{slot}")
            p, q = gateways(owner)[slot], gateways(other)[back]
            links.setdefault((p, q), []).append(
                (index[owner], slot, index[other], back)
            )
    return Slice(
        owners,
        np.array([rings[c] for c in owners]),
        radius,
        {ports: np.array(rows, dtype=int).T for ports, rows in links.items()},
    )


def source_words(level, owners, arm):
    key = word if level <= LAST_LEGACY_LEVEL else wide_word
    return np.array(
        [
            0 if arm == "blank" else key(BASE + level, owner, 0) & 4095
            for owner in owners
        ],
        dtype=np.uint16,
    )


@cache
def rotation(p, q, count):
    # On a heralded pure sector the sum of the two Kraus blocks is the unitary.
    return sum(operators(p, q, count, SHOTS))


def evolve(layout, level, core_radius, sweeps, draw, arm="native"):
    """Report all eight-shot sign banks and both detector words on the core."""
    if (
        not 0 < sweeps < 2**32
        or core_radius < 0
        or layout.radius < core_radius + sweeps
    ):
        raise ValueError("The initial neighborhood must include one halo hop per sweep")
    if arm not in ARMS:
        raise ValueError("Unknown formation arm")
    owners = layout.owners
    distances = layout.distance
    selected = np.flatnonzero(distances <= core_radius)
    core_index = np.full(len(owners), -1, dtype=int)
    core_index[selected] = np.arange(len(selected))
    words = source_words(level, owners, arm)
    bits = 1 << np.arange(12)
    sectors = (words[:, None] & bits) != 0
    stocks = np.where(sectors[..., None], Y, X).astype(complex)
    banks = np.zeros((sweeps, len(selected), 33), dtype=np.uint8)
    readers = np.zeros((sweeps, len(selected), 2), dtype=np.uint16)
    meter_owners = tuple(owners[i] for i in selected)
    minimum_margin = 1.0

    def book(sweep, family, slots, a, p, b, q):
        nonlocal minimum_margin
        left, right = stocks[a, p], stocks[b, q]
        product = np.einsum("ij,ij->i", left.conj(), right)
        probability = np.clip((1 - np.abs(product) ** 2) / 2, 0, 1)
        uniforms = np.empty((len(a), SHOTS))
        for slot in np.unique(slots):
            take = slots == slot
            uniforms[take] = draw(
                sweep, family, int(slot), tuple(owners[i] for i in a[take]), SHOTS
            )
        minimum_margin = min(
            minimum_margin, float(np.min(abs(uniforms - probability[:, None])))
        )
        negative = uniforms < probability[:, None]
        if arm == "native":
            totals = negative.sum(axis=1)
            for count in np.unique(totals):
                if count:
                    mask = totals == count
                    turn = rotation(p, q, int(count)).T
                    stocks[a[mask], p] = left[mask] @ turn
                    stocks[b[mask], q] = right[mask] @ turn
        return np.packbits(negative, axis=1, bitorder="little")[:, 0]

    for sweep in range(sweeps):
        outer = layout.radius - sweep
        active = np.flatnonzero(distances <= outer)
        keep = core_index[active] >= 0
        order = range(30) if sweep % 2 == 0 else range(29, -1, -1)
        for index in order:
            p, q = mv.LABELLING[index]
            mask = book(
                sweep, INTERNAL, np.full(len(active), index), active, p, active, q
            )
            banks[sweep, :, index] = mask[keep]
        for (p, q), (a, slot_a, b, slot_b) in layout.links.items():
            use = (
                (distances[a] <= outer)
                & (distances[b] <= outer)
                & (np.minimum(distances[a], distances[b]) < outer)
            )
            if not np.any(use):
                continue
            a, slot_a, b, slot_b = a[use], slot_a[use], b[use], slot_b[use]
            mask = book(sweep, EXTERNAL, slot_a, a, p, b, q)
            for endpoint, slots in ((a, slot_a), (b, slot_b)):
                take = core_index[endpoint] >= 0
                banks[sweep, core_index[endpoint[take]], 30 + slots[take]] = mask[take]
        probability = np.clip(
            1 - np.sum(abs(stocks[selected][:, :, [0, 3]]) ** 2, axis=2), 0, 1
        )
        uniforms = draw(sweep, READER, 0, meter_owners, 24).reshape(-1, 2, 12)
        minimum_margin = min(
            minimum_margin, float(np.min(abs(uniforms - probability[:, None, :])))
        )
        readers[sweep] = (uniforms < probability[:, None, :]) @ bits

    stock = stocks[selected]
    norm_error = float(np.max(abs(np.sum(abs(stock) ** 2, axis=2) - 1)))
    sector_error = float(
        np.max(abs(np.sum(abs(stock[:, :, 3:]) ** 2, axis=2) - sectors[selected]))
    )
    if max(norm_error, sector_error) > 2e-12:
        raise ArithmeticError(
            "Core stock failed its normalization or recorded sector check"
        )
    return {
        "owners": meter_owners,
        "words": words[selected],
        "sign_banks": banks,
        "click_words": readers,
        "norm_error": norm_error,
        "sector_error": sector_error,
        "minimum_draw_margin": minimum_margin,
    }


def summary(result):
    a, b = result["click_words"].transpose(2, 0, 1)
    both = a & b

    def totals(words):
        return [sum(int(w).bit_count() for w in row) for row in words]

    return {
        "clicks_A": totals(a),
        "clicks_B": totals(b),
        "both": totals(both),
        "same_port_both_in_successive_sweeps": totals(both[:-1] & both[1:]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("level", type=int)
    parser.add_argument("center", type=int)
    parser.add_argument("--radius", type=int, default=8)
    parser.add_argument("--sweeps", type=int, default=16)
    parser.add_argument("--arm", choices=ARMS, default="native")
    parser.add_argument(
        "--output", type=Path, help="Write the complete core records as NPZ"
    )
    args = parser.parse_args()
    try:
        cfg = read_protocol(args.protocol)
        if not 0 <= args.level <= 202 or args.radius < 0 or not 0 < args.sweeps < 2**32:
            raise ValueError(
                "Use a level from 0 to 202, a nonnegative radius, and positive sweeps"
            )
        gateways = (
            archived_gateways(cfg, args.level, carrier.federation(args.level))
            if args.level <= 2
            else certified_gateways(cfg, args.level)
        )
        layout = build_slice(
            cfg, args.level, args.center, args.radius + args.sweeps, gateways
        )
        result = evolve(
            layout,
            args.level,
            args.radius,
            args.sweeps,
            wide_draws(args.level),
            args.arm,
        )
    except (ArithmeticError, ValueError) as exc:
        parser.exit(1, f"Slice refused. {exc}\n")
    facts = {
        "draw_scheme": SCHEME,
        "level": args.level,
        "center": str(args.center),
        "radius": args.radius,
        "sweeps": args.sweeps,
        "arm": args.arm,
        "core_owners": len(result["owners"]),
        "evolved_owners": len(layout.owners),
        "minimum_draw_margin": result["minimum_draw_margin"],
        **summary(result),
    }
    if args.output:
        with args.output.open("xb") as stream:
            np.savez_compressed(
                stream,
                owners=np.array([str(c) for c in result["owners"]]),
                words=result["words"],
                sign_banks=result["sign_banks"],
                click_words=result["click_words"],
                metadata=json.dumps(facts),
            )
    print(json.dumps(facts, indent=2))


if __name__ == "__main__":
    main()
