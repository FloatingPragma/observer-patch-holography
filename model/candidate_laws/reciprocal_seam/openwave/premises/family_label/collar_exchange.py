"""Family label premise: the collar exchange alone as the transport, and band levels by mouth triple.

From the RER root:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/family_label/collar_exchange.py

The register is the twelve-port address of one load-one stock, held coherently over the ports of its owner: a
commissioned construction (a settled single holds a sharp mouth pointer at the terminal cut, and primary settlement
has no port frame). The transport is the declared exchange and squared-load contrast of
particles/FLAVOUR_TRANSPORT.md, H = 8 D + (D - A)/2, with the gateway seams of the construction inside the
generator and no booked contact. The exposure is the parameter of that exchange. It is no reading of an observer's
clock.

Part 1. The source owner S prepares the three band values (frame coordinates x, y, z of the registered oriented
cell frame, a basis declared by this test). For each declared exposure the receiver R reads its home load and,
given arrival, the port address. Recorded: arrival probabilities, the rank of the map from the band of S to the
ports of R, and the total variation between the port laws of two arriving values.

Part 2. S with its three mouths open onto three held receiver sites: levels of 2H = 17 D - A, the three levels
with the largest weight in the band of the cell, and the exact multiplicity pattern of the characteristic
polynomial, for every mouth triple of the Level 1 sphere. The levels are a diagnostic of the declared generator.
No clock reading at a receiver is simulated.

Writes collar-exchange.json beside this file.
"""
import gzip
import json
import os
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(RER))

from model.executable_model.carrier import CELL_SEAMS, automorphisms  # noqa: E402
from model.experiments.joined_seam.current_epoch import oriented_cell_frames  # noqa: E402

RELEASE = "20261203-electric-seams-v1"
SEED = {"level1": 2026120113, "level202": 2026120202}
LAW = "model/candidate_laws/reciprocal_seam"
TILE = f"{LAW}/openwave/row_12/submission_preparation/source/compact-cells.json.gz"
LEVEL1 = f"{LAW}/runs/level1-seed2026120113.npz"
# The run manifest observations/level1/manifest.json lives with the release archive, outside the repository.
# It lists the arrays with the first digest. The second is the digest of the manifest, recorded as a constant.
LEVEL1_SHA256 = "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e"
LEVEL1_MANIFEST_SHA256 = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
COMPONENT = 4293383343
SOURCE, RECEIVER, PARTNER, THIRD_PEER = 1431127786, 1431127787, 1431127797, 1431127789
FACE = (37, 39, 38, 77, 79, 78)                      # Level 1 hexagon; source owner 37, receiver owner 39
EXPOSURES = (0.25, 0.5, 1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144, 233, 377)
ARRIVES = 1e-9                                       # a value arrives when its probability at R exceeds this
REGULAR = ((0, 2, 8), (1, 3, 10))                    # the triples whose mouths a rotation of the cell cycles
PAIRS = ((0, 1, "xy"), (0, 2, "xz"), (1, 2, "yz"))


def digest(relative):
    return sha256((RER / relative).read_bytes()).hexdigest()


def cell_adjacency():
    out = np.zeros((12, 12), dtype=np.int64)
    for a, b in CELL_SEAMS:
        out[a, b] = out[b, a] = 1
    return out


def generator(cells, gates, held=0):
    """2H = 17 D - A on complete cells with the listed gateway seams open; `held` adds single receiver sites."""
    size = 12 * cells + held
    adjacency = np.zeros((size, size), dtype=np.int64)
    for cell in range(cells):
        adjacency[12 * cell:12 * cell + 12, 12 * cell:12 * cell + 12] = cell_adjacency()
    for a, b in gates:
        adjacency[a, b] = adjacency[b, a] = 1
    return 17 * np.diag(adjacency.sum(axis=1)) - adjacency


def band_values():
    frame, _ = oriented_cell_frames()
    coordinates = np.array(frame.evalf(30), dtype=float)
    values = (coordinates / np.linalg.norm(coordinates, axis=1)[:, None]).T
    if not np.allclose(cell_adjacency() @ values, np.sqrt(5) * values):
        raise SystemExit("A frame coordinate lies outside the band")
    return values


def transport(twice_h, source, receiver, values):
    levels, modes = np.linalg.eigh(twice_h.astype(float) / 2)
    prepared = np.zeros((twice_h.shape[0], 3))
    prepared[12 * source:12 * source + 12] = values
    rows, best = [], {"total_variation": 0.0}
    largest_rank = 0
    for exposure in EXPOSURES:
        received = ((modes * np.exp(-1j * levels * exposure)) @ (modes.T @ prepared))[12 * receiver:12 * receiver + 12]
        weights = np.abs(received) ** 2
        arrival = weights.sum(axis=0)
        rank = int((np.linalg.svd(received, compute_uv=False) > 1e-9).sum())
        largest_rank = max(largest_rank, rank)
        distances = []
        for a, b, name in PAIRS:
            if arrival[a] > ARRIVES and arrival[b] > ARRIVES:
                distance = round(float(0.5 * np.abs(weights[:, a] / arrival[a] - weights[:, b] / arrival[b]).sum()), 6)
                distances.append(distance)
                if distance > best["total_variation"]:
                    best = {"total_variation": distance, "values": name, "exposure": exposure,
                            "arrival_probability_xyz": [round(float(v), 6) for v in arrival]}
            else:
                distances.append(None)
        rows.append([exposure, [round(float(v), 6) for v in arrival], rank, distances])
    cells = twice_h.shape[0] // 12
    band = np.kron(np.eye(cells), values @ values.T)
    return {"sites": int(twice_h.shape[0]),
            "band_projector_of_the_cells_commutes_with_the_generator": bool(np.allclose(band @ twice_h, twice_h @ band)),
            "largest_rank_on_the_exposures": largest_rank,
            "largest_total_variation_between_arriving_values": best,
            "per_exposure_arrival_xyz_rank_and_total_variation_xy_xz_yz": rows}


def fixture_constructions():
    tile = json.loads(gzip.decompress((RER / TILE).read_bytes()))
    if [tuple(seam) for seam in tile["internal"]] != list(CELL_SEAMS):
        raise SystemExit("The tile and the carrier list different cell seams")
    case = next(c for c in tile["cases"] if c["board"] == "l202" and c["formation"]["component_id"] == COMPONENT)
    index = {cell["offset"]: i for i, cell in enumerate(case["cells"])}
    ports = {}
    for i, a, j, b in case["gateways"]:
        ports[i, j], ports[j, i] = (a, b), (b, a)

    def seam(owner_a, position_a, owner_b, position_b):
        a, b = ports[index[owner_a], index[owner_b]]
        return (12 * position_a + a, 12 * position_b + b)

    booked = ports[index[SOURCE], index[RECEIVER]]
    return case, {
        "two_cells_S_R": {"cells": [SOURCE, RECEIVER], "gates": [seam(SOURCE, 0, RECEIVER, 1)], "source": 0, "receiver": 1},
        "guide_P_S_R": {"cells": [PARTNER, SOURCE, RECEIVER], "source": 1, "receiver": 2,
                        "gates": [seam(PARTNER, 0, SOURCE, 1), seam(SOURCE, 1, RECEIVER, 2)]},
        "S_with_three_full_peers": {"cells": [PARTNER, SOURCE, RECEIVER, THIRD_PEER], "source": 1, "receiver": 2,
                                    "gates": [seam(PARTNER, 0, SOURCE, 1), seam(SOURCE, 1, RECEIVER, 2),
                                              seam(SOURCE, 1, THIRD_PEER, 3)]},
    }, booked


def level1_face(arrays):
    neighbours, reverse = arrays["neighbors"].astype(int), arrays["reverse"].astype(int)
    mouths, offers = arrays["mouths"].astype(int), arrays["primary_rows"][:, 7].astype(int)
    gates, enrolled = [], True
    for position, owner in enumerate(FACE):
        peer = FACE[(position + 1) % len(FACE)]
        slot = int(np.flatnonzero(neighbours[owner] == peer)[0])
        back = int(reverse[owner, slot])
        enrolled &= bool(offers[owner] >> slot & 1) and bool(offers[peer] >> back & 1)
        gates.append((12 * position + int(mouths[owner, slot]), 12 * ((position + 1) % len(FACE)) + int(mouths[peer, back])))
    triples = [sorted(mouths[owner].tolist()) for owner in FACE]
    return {"cells": list(FACE), "gates": gates, "source": 0, "receiver": 1,
            "every_face_gateway_enrolled_by_both_owners": bool(enrolled),
            "every_owner_has_a_regular_mouth_triple": all(tuple(t) in REGULAR for t in triples)}


def cycling_rotations(triple, twice_h, rotations):
    """Proper port maps of the cell that cycle the three mouths, and whether each is a symmetry of the generator."""
    cycles = ((triple[1], triple[2], triple[0]), (triple[2], triple[0], triple[1]))
    found = [p for p in rotations if tuple(p[m] for m in triple) in cycles]
    symmetric = True
    for p in found:
        image = list(p) + [12 + triple.index(p[m]) for m in triple]
        permutation = np.zeros((15, 15), dtype=np.int64)
        permutation[image, np.arange(15)] = 1
        symmetric &= bool(np.array_equal(permutation @ twice_h, twice_h @ permutation))
    return len(found), symmetric


def mouth_triples(arrays, values, case):
    counts = Counter(tuple(sorted(row)) for row in arrays["mouths"].astype(int).tolist())
    x = sp.Symbol("x")
    coordinates = values.T
    rotations = [p for p in automorphisms(CELL_SEAMS)
                 if np.linalg.det(coordinates[:, list(p)] @ np.linalg.pinv(coordinates)) > 0]
    if len(rotations) != 60:
        raise SystemExit("The cell has other than sixty proper port maps")
    out = {"level1_owners": int(sum(counts.values())),
           "level1_owners_with_a_regular_triple": int(sum(counts[t] for t in REGULAR)),
           "level202_fixture_cells_with_a_regular_triple":
               [sum(tuple(sorted(cell["mouths"])) in REGULAR for cell in case["cells"]), len(case["cells"])],
           "by_triple": {}}
    for triple in sorted(counts, key=lambda t: (t not in REGULAR, t)):
        twice_h = generator(1, [(mouth, 12 + k) for k, mouth in enumerate(triple)], held=3)
        levels, modes = np.linalg.eigh(twice_h.astype(float))
        weight = (np.abs(modes[:12].T @ values) ** 2).sum(axis=1)
        chosen = sorted(np.argsort(-weight)[:3], key=lambda k: levels[k])
        band_levels = [round(float(levels[k]), 6) for k in chosen]
        factors = sp.sqf_list(sp.Matrix(twice_h.tolist()).charpoly(x).as_expr(), x)[1]
        cycling, symmetric = cycling_rotations(triple, twice_h, rotations)
        if (cycling > 0) != (triple in REGULAR):
            raise SystemExit("The regular triples are not the ones with a cycling rotation")
        out["by_triple"]["-".join(map(str, triple))] = {
            "level1_owners": int(counts[triple]), "regular": triple in REGULAR,
            "rotations_of_the_cell_that_cycle_the_mouths": cycling,
            "those_rotations_are_symmetries_of_the_generator": symmetric if cycling else None,
            "band_derived_levels_of_2H": band_levels,
            "band_weight_of_those_levels": [round(float(weight[k]), 4) for k in chosen],
            "distinct_band_derived_levels": 1 + sum(b - a > 1e-7 for a, b in zip(band_levels, band_levels[1:])),
            "distinct_levels_of_the_15": int(sum(sp.degree(f, x) for f, _ in factors)),
            "square_free_factors_degree_and_multiplicity": sorted([int(sp.degree(f, x)), int(m)] for f, m in factors)}
    return out


def compact(value, depth=0):
    """JSON with one key per line; a list without objects stays on one line, a long list of rows gets one row per line."""
    pad, close = " " * (depth + 1), " " * depth
    if isinstance(value, dict) and value:
        body = ",\n".join(f"{pad}{json.dumps(key)}: {compact(item, depth + 1)}" for key, item in value.items())
        return "{\n" + body + "\n" + close + "}"
    if isinstance(value, list) and any(isinstance(item, dict) for item in value):
        return "[\n" + ",\n".join(pad + compact(item, depth + 1) for item in value) + "\n" + close + "]"
    if isinstance(value, list) and value and all(isinstance(item, list) for item in value) and len(json.dumps(value)) > 100:
        return "[\n" + ",\n".join(pad + json.dumps(item) for item in value) + "\n" + close + "]"
    return json.dumps(value)


def main():
    if digest(LEVEL1) != LEVEL1_SHA256:
        raise SystemExit("The Level 1 arrays differ from the release manifest entry")
    arrays = np.load(RER / LEVEL1, allow_pickle=False)
    values = band_values()
    case, constructions, booked = fixture_constructions()
    constructions["level1_hexagon"] = level1_face(arrays)
    result = {
        "release": RELEASE, "seed": SEED,
        "inputs": {"level1_arrays_sha256": digest(LEVEL1),
                   "run_manifest_that_lists_the_level1_arrays_sha256": LEVEL1_MANIFEST_SHA256,
                   "level202_tile_sha256": digest(TILE), "fixture_archive_sha256": case["archive_sha256"],
                   "registered_modules_sha256": {name: digest(name) for name in (
                       "model/executable_model/carrier.py", "model/experiments/joined_seam/current_epoch.py")}},
        "register": "twelve-port address of one load-one stock: a commissioned construction; a settled single holds"
                    " a sharp mouth pointer at the terminal cut and primary settlement has no port frame",
        "generator": "H = 8 D + (D - A)/2 with the gateway seams of the construction open; exposure is its parameter",
        "band_values": "frame coordinates x, y, z of the registered oriented cell frame, declared by this test",
        "exposures": list(EXPOSURES), "arrival_threshold": ARRIVES,
        "booked_gateway_S_port_R_port": list(booked),
        "collar_exchange_as_transport": {},
    }
    for name, construction in constructions.items():
        entry = {key: value for key, value in construction.items() if key not in ("source", "receiver")}
        entry["source_owner"] = construction["cells"][construction["source"]]
        entry["receiver_owner"] = construction["cells"][construction["receiver"]]
        entry.update(transport(generator(len(construction["cells"]), construction["gates"]),
                               construction["source"], construction["receiver"], values))
        result["collar_exchange_as_transport"][name] = entry
    result["band_levels_by_mouth_triple"] = mouth_triples(arrays, values, case)
    text = compact(result) + "\n"
    (HERE / "collar-exchange.json").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
