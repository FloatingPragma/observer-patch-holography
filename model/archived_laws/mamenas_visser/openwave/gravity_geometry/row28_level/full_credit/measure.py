"""Recover a screen ruler and test polarization access from paired contact records."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import shortest_path
from scipy.stats import beta


HERE = Path(__file__).resolve().parent
SMALL = (0, 1, 2, 6)
HELD = (12, 13)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def corner(dart, cross):
    """Outgoing orientations around one vertex, in the shared cyclic order."""
    cycle = []
    current = dart
    while current not in cycle:
        require(len(cycle) < 6, "A screen corner has more than six contacts")
        cycle.append(current)
        face, slot = cross(*current)
        current = (face, (slot + 1) % 3)
    require(current == dart and len(cycle) in (5, 6), "Invalid corner circuit")
    return cycle


def straight_chain(seed, cross):
    initial = corner(seed, cross)
    require(len(initial) == 5, "Seed is not a five-valent corner")
    travel = seed
    for distance in range(1, 20_001):
        arrivals = corner(cross(*travel), cross)
        if len(arrivals) == 5:
            require(seed not in arrivals, "A straight chain returned to its origin")
            return distance
        travel = arrivals[3]
    raise ValueError("Chain exceeded the declared observation window")


def check_contacts(adj, back, gates, first, second):
    f, j = np.nonzero(adj >= 0)
    other, k = adj[f, j], back[f, j]
    require(np.all((k >= 0) & (k < 3)), "Missing return port")
    require(
        np.array_equal(adj[other, k], f) and np.array_equal(back[other, k], j),
        "Nonreciprocal contact",
    )
    gate = gates[f, j].astype(int)
    require(np.all((gate % 16 < 12) & (gate // 16 < 12)), "Invalid material port")
    require(
        np.array_equal(gates[other, k], 16 * (gate % 16) + gate // 16),
        "Endpoints disagree on material ports",
    )
    for words in (first, second):
        require(
            np.array_equal(words[f, j], words[other, k]),
            "Endpoints disagree on a posted word",
        )
    return len(f) // 2


def instrument(adj, back):
    def cross(f, j):
        require(adj[f, j] >= 0, "Survey did not include this contact")
        return int(adj[f, j]), int(back[f, j])

    return cross


def complete_screen(adj, back):
    cross = instrument(adj, back)
    vertices = np.full(adj.shape, -1, dtype=np.int32)
    degrees = []
    for f, j in np.ndindex(adj.shape):
        if vertices[f, j] == -1:
            ring = corner((f, j), cross)
            for cell, slot in ring:
                require(vertices[cell, slot] == -1, "Incompatible corner circuits")
                vertices[cell, slot] = len(degrees)
            degrees.append(len(ring))
    defect = np.flatnonzero(np.asarray(degrees) == 5)
    require(len(defect) == 12, "Incorrect number of five-valent corners")
    src = vertices.ravel()
    dst = np.roll(vertices, -1, axis=1).ravel()
    graph = coo_matrix(
        (np.ones(len(src), np.int8), (src, dst)), shape=(len(degrees), len(degrees))
    ).tocsr()
    distances = shortest_path(graph, directed=False, indices=defect, unweighted=True)[
        :, defect
    ]
    require(np.all(np.isfinite(distances)), "Disconnected exceptional corners")
    values, counts = np.unique(
        distances[np.triu_indices(12, 1)].astype(int), return_counts=True
    )
    return {
        "compared_corners": len(degrees),
        "five_valent": 12,
        "six_valent": len(degrees) - 12,
        "shortest_separation": int(values[0]),
        "exceptional_pair_distances": {
            str(v): int(c) for v, c in zip(values, counts, strict=True)
        },
    }


def level_from_ruler(hops):
    require(
        hops > 0 and hops & (hops - 1) == 0,
        "Ruler is outside the uniform screen family",
    )
    return hops.bit_length() - 1


def measure_stars(rows):
    """A spoke contains the two words, ports and both observers' receipts at two epochs."""
    own, peer, g, h, a, b, c, d = np.moveaxis(rows.astype(np.int32), -1, 0)
    require(np.all(h == (g % 16) * 16 + g // 16), "Nonreciprocal star ports")
    require(np.all((a == b) & (c == d)), "The star endpoints disagree on their receipt")
    ports = np.sort(g % 16, axis=1)
    require(np.all(np.diff(ports, axis=1) > 0), "Assumed three distinct central ports")
    require(np.all(own == own[:, :1]), "Inconsistent central herald")
    unlike = ((own >> (g % 16)) & 1) != ((peer >> (g // 16)) & 1)
    return np.all(unlike, axis=1)


def read(filename):
    reports = {}
    with np.load(filename, allow_pickle=False) as data:
        for level in (*SMALL, *HELD):
            prefix = f"L{level}_"
            adj, back, gates, a, b = (
                data[prefix + x] for x in ("adj", "back", "gate", "first", "second")
            )
            seed = tuple(map(int, data[prefix + "seed"]))
            contacts = check_contacts(adj, back, gates, a, b)
            cross = instrument(adj, back)
            hops = straight_chain(seed, cross)
            observed = level_from_ruler(hops)
            require(
                observed == level, "Screen ruler did not recover the supplied depth"
            )
            row = {
                "reciprocal_contacts_compared": contacts,
                "straight_path_edges": hops,
                "inferred_level": observed,
            }
            if level in SMALL:
                row.update(complete_screen(adj, back))
                require(
                    hops == row["shortest_separation"],
                    "Straight and shortest instruments disagree",
                )
            if level:
                isolated = measure_stars(data[prefix + "stars"])
                total = len(isolated)
                count = int(isolated.sum())
                row.update(
                    {"stars": total, "isolated": count, "fraction": count / total}
                )
                if level in HELD:
                    # Bonferroni across both held screens, two binomial tails per screen.
                    tail = 0.01 / 4
                    row["joint_99_interval"] = [
                        float(beta.ppf(tail, count, total - count + 1)) if count else 0,
                        float(beta.isf(tail, count + 1, total - count))
                        if count < total
                        else 1,
                    ]
                    row["isolated_by_stratum"] = (
                        isolated.reshape(80, 128).sum(axis=1).tolist()
                    )
            if level == 2:
                # Keep the address book and replace every posted sign by the same quiet sign.
                quiet = np.zeros_like(a)
                require(
                    check_contacts(adj, back, gates, quiet, quiet) == contacts,
                    "Quiet control changed geometry",
                )
                row["quiet_sign_control_hops"] = straight_chain(seed, cross)
                changed = a.copy()
                changed[seed] ^= 1
                try:
                    check_contacts(adj, back, gates, changed, b)
                except ValueError as error:
                    require(
                        str(error) == "Endpoints disagree on a posted word",
                        "Wrong control failure",
                    )
                    row["unilateral_word_change_detected"] = True
                else:
                    raise ValueError("Unilateral word change went undetected")
            reports[str(level)] = row
    # The exponent is stored in log form so there is no floating underflow.
    power = 5 * 4**202
    return {
        "law": "Mamenas–Visser, registered fixed-sector formation",
        "surveys": reports,
        "per_central_child_isolation_probability": "1/8",
        "level_202_independent_stars": str(power),
        "log10_upper_bound_no_isolated_stars_at_level_202": power * math.log10(7 / 8),
        "records_sha256": hashlib.sha256(filename.read_bytes()).hexdigest(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write",
        action="store_true",
        help="write the first result in an empty destination",
    )
    args = parser.parse_args()
    results = read(HERE / "contacts.npz")
    output = HERE / "results.json"
    if args.write:
        with output.open("x") as stream:
            json.dump(results, stream, indent=2)
            stream.write("\n")
    else:
        require(
            results == json.loads(output.read_bytes()), "Reconstructed values changed"
        )
    for level, row in results["surveys"].items():
        print(
            f"Level {level}: {row['straight_path_edges']} edges; isolated cells "
            f"{row.get('isolated', 0)}/{row.get('stars', 0)}"
            if "stars" in row
            else f"Level {level}: {row['straight_path_edges']} edge"
        )
