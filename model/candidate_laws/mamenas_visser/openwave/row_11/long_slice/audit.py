"""Audit the eight-shot slice against My Passport and a padded density solver."""

import argparse
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import carrier
from model.experiments.mamenas_visser_formation import deep, dynamic_slice as sim
from model.experiments.mamenas_visser_formation.reader import peer
from model.experiments.mamenas_visser_formation.reference import BASE, EFFECT, X, Y

HERE = Path(__file__).resolve().parent
RADIUS, SWEEPS = 12, 24


def historical_draws(cfg, level, board):
    groups, count = deep.schedule(board)
    rng = np.random.default_rng(BASE + 100 + level)
    banks = np.empty((deep.SWEEPS, count, 8))
    meters = np.empty((deep.SWEEPS, board.cells, 24))
    for time in range(deep.SWEEPS):
        order = groups if time % 2 == 0 else [*reversed(groups[:-1]), groups[-1]]
        for group in order:
            for _, _, _, _, ids in group:
                banks[time, ids] = rng.random((len(ids), 8))
        meters[time] = (
            rng.random((2, board.cells, 12)).transpose(1, 0, 2).reshape(-1, 24)
        )

    edge_ids = {}
    for i, (a, b) in enumerate(board.external, start=30 * board.cells):
        edge_ids[tuple(sorted((int(a) // 12, int(b) // 12)))] = i
    bank_ids = np.array(
        [
            [owner + s * board.cells for s in range(30)]
            + [
                edge_ids[tuple(sorted((owner, peer(cfg, level, owner, k)[0])))]
                for k in range(3)
            ]
            for owner in range(board.cells)
        ]
    )

    def draw(time, family, slot, owners, count):
        if family == sim.READER:
            return meters[time, list(owners)]
        return banks[
            time, bank_ids[list(owners), slot + (30 if family == sim.EXTERNAL else 0)]
        ]

    return draw, bank_ids


def archive_check(cfg, archive):
    files = json.loads((Path(sim.__file__).with_name("manifest.json")).read_bytes())[
        "files"
    ]
    output = []
    for level in (0, 2):
        board = carrier.federation(level)
        gates = sim.archived_gateways(cfg, level, board)
        gate_bytes = (archive / f"L{level}.gates").read_bytes()
        assert sha256(gate_bytes).hexdigest() == files[f"L{level}.gates"]["sha256"]
        for owner in range(board.cells):
            for slot, p in enumerate(gates(owner)):
                other, back = peer(cfg, level, owner, slot)
                assert gate_bytes[3 * owner + slot] == p | (gates(other)[back] << 4)
        draw, ids = historical_draws(cfg, level, board)
        extent = max(sim.neighborhood(cfg, level, 0, board.cells).values())
        full = sim.build_slice(cfg, level, 0, extent + deep.SWEEPS, gates)
        cut = sim.build_slice(cfg, level, 0, 6, gates)
        for arm in sim.ARMS:
            name = f"L{level}.deep.{arm}.npz"
            assert (
                sha256((archive / name).read_bytes()).hexdigest()
                == files[name]["sha256"]
            )
            with np.load(archive / name, allow_pickle=False) as expected:
                for region, radius, length in (
                    (full, extent, deep.SWEEPS),
                    (cut, 2, 4),
                ):
                    result = sim.evolve(region, level, radius, length, draw, arm)
                    owners = list(result["owners"])
                    np.testing.assert_array_equal(
                        result["words"], expected["words"][owners]
                    )
                    np.testing.assert_array_equal(
                        result["sign_banks"],
                        expected["AB_minus_masks"][:length, ids[owners]],
                    )
                    np.testing.assert_array_equal(
                        result["click_words"],
                        expected["polarization_click_words"][
                            :length, :, owners
                        ].transpose(0, 2, 1),
                    )
                    output.append(
                        {
                            "archive": name,
                            "sweeps": length,
                            "core_owners": len(owners),
                            "simulated_owners": len(region.owners),
                            "endpoint_bank_bytes_matched": int(
                                result["sign_banks"].size
                            ),
                            "reader_bits_matched": int(12 * result["click_words"].size),
                        }
                    )
    return output


@cache
def independent_turn(p, q, negative):
    setting = np.sqrt(min(2.0, negative / 2))
    unitary = np.zeros((6, 6))
    for block, frame in enumerate(mv.port_vectors()):
        u, v = frame[p], frame[q]
        rotvec = -np.pi / 5 * (setting * (u + v) / 4 + setting**2 * np.cross(u, v) / 8)
        axis = slice(3 * block, 3 * block + 3)
        unitary[axis, axis] = Rotation.from_rotvec(rotvec).as_matrix()
    return unitary


def padded_density(layout, level, radius, sweeps, draw):
    """Evolve every included cell throughout, with a hard wall at the outer edge."""
    owners = layout.owners
    selected = np.flatnonzero(layout.distance <= radius)
    all_cells = np.arange(len(owners))
    words = sim.source_words(level, owners, "native")
    bits = 1 << np.arange(12)
    rho = np.where(
        (words[:, None, None, None] & bits[None, :, None, None]) > 0,
        np.outer(Y, Y),
        np.outer(X, X),
    )
    meter_owners = tuple(owners[c] for c in selected)
    banks = []
    clicks = []
    seen = np.empty((len(owners), 33), dtype=np.uint8)

    def contact(time, family, slot, a, p, b, q):
        left, right = rho[a, p], rho[b, q]
        p_minus = np.clip((1 - np.einsum("nij,nji->n", left, right)) / 2, 0, 1)
        minus = (
            draw(time, family, slot, tuple(owners[i] for i in a), 8) < p_minus[:, None]
        )
        counts = minus.sum(axis=1)
        for count in np.unique(counts):
            take = counts == count
            u = independent_turn(p, q, int(count))
            rho[a[take], p], rho[b[take], q] = (
                u @ left[take] @ u.T,
                u @ right[take] @ u.T,
            )
        return np.packbits(minus, axis=1, bitorder="little")[:, 0]

    for time in range(sweeps):
        seen.fill(0)
        # Reversing the gateway iteration from the production engine is valid
        # since each physical port belongs to at most one of these contacts.
        order = range(30) if time % 2 == 0 else reversed(range(30))
        for seam in order:
            p, q = mv.LABELLING[seam]
            seen[:, seam] = contact(
                time, sim.INTERNAL, seam, all_cells, p, all_cells, q
            )
        for (p, q), columns in reversed(tuple(layout.links.items())):
            a, slot_a, b, slot_b = columns
            for slot in set(slot_a.tolist()):
                mask = slot_a == slot
                raw = contact(time, sim.EXTERNAL, slot, a[mask], p, b[mask], q)
                seen[a[mask], 30 + slot] = raw
                seen[b[mask], 30 + slot_b[mask]] = raw
        probability = np.einsum("npij,ji->np", rho[selected], EFFECT)
        variates = draw(time, sim.READER, 0, meter_owners, 24).reshape(-1, 2, 12)
        banks.append(seen[selected].copy())
        clicks.append((variates < probability[:, None, :]) @ bits)
    return {
        "owners": meter_owners,
        "words": words[selected],
        "sign_banks": np.array(banks),
        "click_words": np.array(clicks),
    }


def check_equal(a, b):
    assert a["owners"] == b["owners"]
    for field in ("words", "sign_banks", "click_words"):
        np.testing.assert_array_equal(a[field], b[field], err_msg=field)


def independent_topology(cfg, level, owners):
    """Recover shared seam identities from exact nested triangle vertex IDs."""
    from ...gravity_geometry.row28_level.level202_gateway import check

    roots = check.Sphere(json.loads((check.HERE / "inputs.json").read_bytes())).faces
    midpoints = {}

    def midpoint(a, b):
        edge = tuple(sorted((a, b)))
        if edge not in midpoints:
            midpoints[edge] = 12 + len(midpoints)
        return midpoints[edge]

    @cache
    def vertices(depth, owner):
        if depth == 0:
            return roots[owner]
        parent, child = divmod(owner, 4)
        a, b, c = vertices(depth - 1, parent)
        ab, bc, ca = midpoint(a, b), midpoint(b, c), midpoint(c, a)
        return ((a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca))[child]

    count = 0
    width = 4**level
    roots_limits = {
        face * width + offset for face in range(20) for offset in (0, width - 1)
    }
    for owner in sorted(set(owners) | roots_limits):
        triangle = vertices(level, owner)
        for slot in range(3):
            other, back = peer(cfg, level, owner, slot)
            neighbor = vertices(level, other)
            assert (triangle[slot], triangle[(slot + 1) % 3]) == (
                neighbor[(back + 1) % 3],
                neighbor[back],
            )
            count += 1
    return count


def level202_check(cfg):
    donor = json.loads(
        gzip.decompress(
            (HERE.parent / "level202_slice" / "records.json.gz").read_bytes()
        )
    )
    level, center = 202, int(donor["windows"][0]["source"])
    geometry = sim.certified_gateways(cfg, level)
    layout = sim.build_slice(cfg, level, center, RADIUS + SWEEPS, geometry)
    draw = sim.wide_draws(level)
    native = sim.evolve(layout, level, RADIUS, SWEEPS, draw)
    oracle = padded_density(layout, level, RADIUS, SWEEPS, draw)
    check_equal(native, oracle)
    wider = sim.build_slice(cfg, level, center, layout.radius + 2, geometry)
    check_equal(native, sim.evolve(wider, level, RADIUS, SWEEPS, draw))
    pinch = sim.evolve(layout, level, RADIUS, SWEEPS, draw, "pinch")
    assert not pinch["click_words"].any()
    np.testing.assert_array_equal(pinch["words"], native["words"])

    # One missing halo ring can reach the outer reported ring only on the
    # final sweep. The audit detects the contaminated outer readings.
    truncated = sim.build_slice(cfg, level, center, layout.radius - 1, geometry)
    short = padded_density(truncated, level, RADIUS, SWEEPS, draw)
    distances = sim.neighborhood(cfg, level, center, RADIUS)
    ring = np.array([distances[c] for c in native["owners"]])
    changed = (native["click_words"] != short["click_words"]).any(axis=2)
    sign_changed = (native["sign_banks"] != short["sign_banks"]).any(axis=2)
    assert not any(
        np.any(flags[:-1]) or np.any(flags[:, ring < RADIUS])
        for flags in (changed, sign_changed)
    )

    # A more severe underpadding control must visibly alter retained records.
    bare = sim.build_slice(cfg, level, center, RADIUS, geometry)
    bad = padded_density(bare, level, RADIUS, 4, draw)
    spoiled = int(np.count_nonzero(bad["click_words"] != native["click_words"][:4]))
    assert spoiled > 0
    assert native["minimum_draw_margin"] > 1e-12
    facts = {
        "level": level,
        "center": str(center),
        "radius": RADIUS,
        "sweeps": SWEEPS,
        "draw_scheme": sim.SCHEME,
        "core_owners": len(native["owners"]),
        "initial_halo_owners": len(layout.owners),
        "wider_halo_owners": len(wider.owners),
        "oriented_seams_matched_by_vertex_ids": independent_topology(
            cfg, level, wider.owners
        ),
        "dense_endpoint_banks_matched": int(native["sign_banks"].size),
        "dense_reader_bits_matched": int(12 * native["click_words"].size),
        "pinch_clicks": int(np.count_nonzero(pinch["click_words"])),
        "short_halo_changed_reader_owners": int(np.count_nonzero(changed)),
        "short_halo_changed_sign_owners": int(np.count_nonzero(sign_changed)),
        "bare_boundary_changed_click_words_first_four": spoiled,
        "minimum_draw_margin": native["minimum_draw_margin"],
        "maximum_final_norm_error": native["norm_error"],
        "maximum_final_sector_error": native["sector_error"],
        **sim.summary(native),
    }
    return facts, native


def check_wide_trajectory(cfg, core, path):
    with np.load(path, allow_pickle=False) as wide:
        meta = json.loads(str(wide["metadata"]))
        assert (meta["level"], meta["radius"], meta["sweeps"]) == (202, 16, 48)
        index = {int(owner): i for i, owner in enumerate(wide["owners"])}
        overlap = [index[owner] for owner in core["owners"]]
        np.testing.assert_array_equal(wide["words"][overlap], core["words"])
        for field in ("sign_banks", "click_words"):
            np.testing.assert_array_equal(wide[field][:SWEEPS, overlap], core[field])
        banks = wide["sign_banks"]
        links = 0
        for owner, row in index.items():
            for slot in range(3):
                other, back = peer(cfg, 202, owner, slot)
                if other > owner and other in index:
                    np.testing.assert_array_equal(
                        banks[:, row, 30 + slot], banks[:, index[other], 30 + back]
                    )
                    links += 1
        assert len(index) == 409 and links == 576
        assert meta["minimum_draw_margin"] > 1e-12
        extent = sim.neighborhood(cfg, 202, int(meta["center"]), 64)
        assert len(extent) == 6241 and independent_topology(cfg, 202, extent) == 18843


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    protocol = args.archive / "protocol.json"
    cfg = sim.read_protocol(protocol)
    archive = archive_check(cfg, args.archive)
    facts, native = level202_check(cfg)
    report = {
        "protocol_sha256": sha256(protocol.read_bytes()).hexdigest(),
        "archive_comparisons": archive,
        "level202": facts,
    }
    receipt = HERE / "audit.json"
    trajectory = HERE / "trajectory.npz"
    arrays = {name: native[name] for name in ("words", "sign_banks", "click_words")}
    arrays["owners"] = np.array([str(c) for c in native["owners"]])
    data = json.dumps(report, indent=2) + "\n"
    if args.write:
        with receipt.open("x") as output:
            output.write(data)
        with trajectory.open("xb") as output:
            np.savez_compressed(output, **arrays)
    else:
        if json.loads(receipt.read_text()) != report:
            raise ValueError("Slice audit receipt differs")
        with np.load(trajectory, allow_pickle=False) as deposited:
            for key, expected in arrays.items():
                np.testing.assert_array_equal(deposited[key], expected, err_msg=key)
        check_wide_trajectory(cfg, native, HERE / "wide_trajectory.npz")
    print(json.dumps(report["level202"], indent=2))


if __name__ == "__main__":
    main()
