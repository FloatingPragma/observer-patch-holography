"""Check compact-mode reachability for a joint gateway and electric instrument."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import file_digest, sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from model.executable_model.carrier import CELL_SEAMS


CAMERAS = {
    "row9": (
        "c0860409023144b2658b6594d4cee3328e08152ef3b2e1e2a25bf0213066e9be",
        1569296118,
    ),
    "face": (
        "b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4",
        1597173462,
    ),
}


def check(condition, description):
    if not np.all(condition):
        raise ValueError(description)


def cell():
    graph = np.zeros((12, 12), dtype=int)
    for a, b in CELL_SEAMS:
        graph[a, b] = graph[b, a] = 1
    check(graph.sum(axis=0) == 5, "Wrong native cell graph")
    unit = np.eye(12, dtype=int)
    opposite = unit + graph + graph @ graph == 0
    check(opposite.sum(axis=0) == 1, "Expected one antipode at each port")
    antipodes = opposite.argmax(axis=1)
    check(antipodes[antipodes] == np.arange(12), "Antipodes do not pair")
    return graph, np.minimum(np.arange(12), antipodes)


def projector(graph, pairs, mouths):
    # The adjacency −1 sector is even on antipodal pairs with zero sum.
    active = ~np.isin(pairs, pairs[list(mouths)])
    n = len(set(pairs[active]))
    rows = np.where(active[:, None] & active, n * (pairs[:, None] == pairs) - 1, 0)
    norm = 2 * n
    check(rows @ rows == norm * rows, "Wrong compact projector")
    check(rows @ graph == -rows, "Projector is outside the energy-three sector")
    check(rows[:, list(mouths)] == 0, "Compact mode has gateway support")
    return rows, norm


def chart_table():
    path = Path(__file__).resolve().parents[3] / "coupled/table-contract.json"
    raw = path.read_bytes()
    check(
        sha256(raw).hexdigest()
        == "47142f2e53356f9c666491bf70c4db7a6f43ec3b7bd517f56237e36fa0317cb8",
        "Wrong signed chart table",
    )
    maps = np.asarray(json.loads(raw)["chart_action_order"])
    check(
        maps.shape == (120, 12) and np.all(np.sort(maps, axis=1) == np.arange(12)),
        "Invalid chart menu",
    )
    return maps


def archive_bookings(folder, manifest):
    raw = manifest.read_bytes()
    digest = sha256(raw).hexdigest()
    check(
        digest == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
        "Wrong Level 202 electric manifest",
    )
    registered = json.loads(raw)
    owners = registered["owners"]
    columns = {
        "rows.u8": ("u1", (owners, 48)),
        "electric.i8": ("i1", (owners, 8)),
        "ports.u8": ("u1", (owners, 3)),
        "neighbors.u32": ("<u4", (owners, 3)),
        "reverse.u8": ("u1", (owners, 3)),
        "core-mask.u8": ("u1", (owners,)),
    }
    data = {}
    for name, (dtype, shape) in columns.items():
        path = folder / name
        expected = registered["files"][f"level202-r3000/material/{name}"]
        with path.open("rb") as stream:
            check(
                file_digest(stream, "sha256").hexdigest() == expected["sha256"],
                f"Bad archive member {name}",
            )
        data[name] = np.memmap(path, dtype, "r", shape=shape)

    rows, electric, ports, neighbors, reverse, core = data.values()
    chart = chart_table()
    counts, choices = Counter(), set()
    for start in range(0, owners, 250_000):
        end = min(owners, start + 250_000)
        a = np.flatnonzero((core[start:end] == 1) & (rows[start:end, 22] == 1)) + start
        s = rows[a, 23]
        check(s < 3, "Bad outbound slot")
        b = neighbors[a, s]
        t = reverse[a, s]
        check((b < owners) & (t < 3), "Missing reciprocal endpoint")
        check(
            (neighbors[b, t] == a) & (reverse[b, t] == s) & (rows[a, 47] == 1),
            "Uncertified or nonreciprocal booking",
        )
        p, q = ports[a, s], ports[b, t]
        check((p < 12) & (q < 12), "Invalid physical port")
        check(
            (rows[a, 25] == p)
            & (rows[a, 26] == q)
            & (rows[a, 27] == p)
            & (rows[a, 28] == q),
            "Booked transport left the physical gateway",
        )
        selected = rows[a, 24]
        check(selected < len(chart), "Missing signed chart")
        check(chart[selected, p] == q, "Bad chart image")
        check(
            (electric[a, 7] == s) & (electric[b, 7] == t),
            "Electric receipt uses another port",
        )
        check(
            (electric[a, 3] == -electric[b, 3])
            & (electric[a, 4] == electric[a, s])
            & (electric[b, 4] == electric[b, t]),
            "Reciprocal electric return disagrees",
        )
        check(
            electric[a, 3] - electric[a, 4] == electric[b, 6] - electric[a, 6],
            "Wrong transferred charge",
        )
        choices.update(selected.tolist())
        born = rows[a, 2] == 2
        mates = neighbors[a[born], rows[a[born], 3]]
        counts["bookings"] += len(a)
        counts["from_formed_stocks"] += int(born.sum())
        counts["from_formed_stocks_to_third_observers"] += int((b[born] != mates).sum())
    return {
        "manifest_sha256": digest,
        "counts": dict(counts),
        "signed_charts_booked": len(choices),
    }


def run(data):
    graph, pairs = cell()
    layouts = {
        mouths: projector(graph, pairs, mouths) for mouths in combinations(range(12), 3)
    }
    perms = chart_table()
    blocks_checked = charts_checked = 0
    ranks = Counter()
    for mouths, (p, norm) in layouts.items():
        ranks[int(p.trace() // norm)] += 1
        # Extend the orbital detector by zero on the three exterior endpoints.
        detector = np.pad(p, ((0, 3), (0, 3)))
        for gateway, exterior in zip(mouths, range(12, 15), strict=True):
            # Matrix units span the matter support of any local Kraus block on
            # this gateway, each with an arbitrary operator on the other records.
            for row, column in product((gateway, exterior), repeat=2):
                basis = np.zeros_like(detector)
                basis[row, column] = 1
                check(
                    (detector @ basis == 0) & (basis @ detector == 0),
                    "Gateway block can feed compact",
                )
                blocks_checked += 1
        for mapping in perms:
            image = tuple(sorted(int(mapping[mouth]) for mouth in mouths))
            q, q_norm = layouts[image]
            check(
                q_norm * p == norm * q[np.ix_(mapping, mapping)],
                "Proper chart changed compact support",
            )
            charts_checked += 1

    manifest = json.loads((data / "manifest.json").read_text())
    receipts = []
    for name, (expected, owner) in CAMERAS.items():
        raw = (data / f"{name}.json").read_bytes()
        digest = sha256(raw).hexdigest()
        check(
            digest == manifest["cameras"][name]["sha256"] == expected,
            "Camera digest differs",
        )
        camera = json.loads(raw)
        check(
            camera["release"] == "20261203-electric-seams-v1",
            "Camera uses a different release",
        )
        row = next(row for row in camera["nodes"] if row[0] == owner)
        (birth,) = (slot for slot, word in enumerate(row[6]) if word >> 4 == 1)
        check(row[8][5:7] == [0, -3], "Camera did not read formation on vacancy")
        mouths = tuple(sorted(row[3]))
        p, norm = layouts[mouths]
        mouth = row[3][birth]
        interior = [int(i) for i in np.flatnonzero(graph[mouth]) if p[i, i] != 0]
        check(len(interior) > 0, "Missing single inward-contact control")
        chosen = interior[0]
        receipts.append(
            {
                "camera": name,
                "camera_sha256": digest,
                "owner_offset": owner,
                "birth_depth": row[7][birth],
                "birth_mouth": mouth,
                "gateway_mouths": list(mouths),
                "untouched_compact_weight": "0",
                "after_supplied_inward_target": chosen,
                "after_supplied_inward_compact_weight": str(
                    Fraction(int(p[chosen, chosen]), norm)
                ),
            }
        )
    return {
        "gateway_block_matrix_units": blocks_checked,
        "three_mouth_layouts": len(layouts),
        "layout_and_proper_chart_checks": charts_checked,
        "compact_ranks": dict(ranks),
        "same_tag_camera_controls": receipts,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cameras", type=Path)
    parser.add_argument("--material", type=Path)
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if bool(args.material) != bool(args.manifest):
        parser.error("Supply both --material and --manifest for the full archive audit")
    evidence = run(args.cameras)
    if args.material:
        evidence["full_archive"] = archive_bookings(args.material, args.manifest)
    result = json.dumps(evidence, indent=2) + "\n"
    if args.verify and args.verify.read_text() != result:
        raise ValueError("Joint gateway audit has changed")
    print(result, end="")
