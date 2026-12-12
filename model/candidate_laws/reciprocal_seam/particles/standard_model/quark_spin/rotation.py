"""Unconditional exchanges of the two identified tips over a signed chart cover."""

import argparse
import json
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import numpy as np

from ....openwave.premises.spin_and_exchange import lifts
from ....openwave.row_12.closed_components.measure import require
from .certify import certify, characters
from .holding import banks
from .native import strict_reference

HERE = Path(__file__).resolve().parent
TOL = 1e-9


def close(x, y, name):
    require(np.max(np.abs(x - y)) < TOL, name)


def group():
    """120 published word witnesses. Check every product before taking a quotient."""
    rows = json.loads(lifts.CERT.read_bytes())["port_maps_and_native_word_witnesses"]
    turns, _ = lifts.registered_float_turns()
    points = np.array(lifts.oriented_cell_frames()[0].evalf(), dtype=float).T
    points /= np.linalg.norm(points, axis=1)[:, None]
    maps = np.array([r["map"] for r in rows for _ in range(2)])
    matrices = []
    for r in rows:
        for word in r["vertex_generator_words"]:
            u = np.eye(5, dtype=complex)
            for p in word:
                u = turns[p] @ u
            close((u[:3, :3] @ points.T).T, points[r["map"]], "slow chart")
            matrices.append(u)
    matrices = np.array(matrices)
    n = len(matrices)
    require(n == 120, "lift count")
    close(matrices[0], np.eye(5), "identity")
    close(matrices[1], np.diag([1, 1, 1, -1, -1]), "central lift")

    def index(matrix):
        hits = np.flatnonzero(np.max(abs(matrices - matrix), axis=(1, 2)) < TOL)
        require(len(hits) == 1, "signed word")
        return int(hits[0])

    vertices = np.array([index(u) for u in turns])
    unsigned = {tuple(m): 2 * i for i, m in enumerate(maps[::2])}
    lookup = np.array([[unsigned[tuple(m[q])] for q in maps] for m in maps])
    product = matrices[:, None] @ matrices[None, :]
    mul = lookup + (np.max(abs(matrices[lookup] - product), axis=(2, 3)) > TOL)
    close(matrices[mul], product, "word closure")
    require(
        np.array_equal(
            mul[mul[:, :, None], np.arange(n)], mul[np.arange(n)[:, None, None], mul]
        ),
        "associativity",
    )
    require(
        np.array_equal(mul[1], np.arange(n) ^ 1) and np.array_equal(mul[1], mul[:, 1]),
        "centre",
    )
    require(np.all(np.sort(mul) == np.arange(n)), "cancellation")
    inverse = np.argmin(mul, axis=1)
    require(set(inverse[vertices]) == set(vertices), "paired lifts")
    halves = [i for i in range(0, n, 2) if mul[i, i] == 1]
    perpendicular = [
        (a, b) for a, b in combinations(halves, 2) if mul[a, b] == mul[b, a] ^ 1
    ]
    require(len(halves) == len(perpendicular) == 15, "half turns")
    blocks = sorted({tuple(sorted((a, b, mul[a, b] & ~1))) for a, b in perpendicular})
    require(len(blocks) == 5, "five frames")
    marker = np.array(
        [
            [
                blocks.index(
                    tuple(sorted(mul[mul[g, a], inverse[g]] & ~1 for a in block))
                )
                for block in blocks
            ]
            for g in range(n)
        ]
    )
    # G/C5 covers the twelve ports twice. Changing a coset representative has no effect.
    h = [0]
    for _ in range(4):
        h.append(mul[vertices[0], h[-1]])
    require(len(set(h)) == 5 and mul[vertices[0], h[-1]] == 0, "vertex order")
    cosets = sorted({tuple(sorted(mul[i, h])) for i in range(n)})
    require(len(cosets) == 24, "address count")
    deck = np.array(
        [
            [cosets.index(tuple(sorted(mul[g, list(c)]))) for c in cosets]
            for g in range(n)
        ]
    )
    ports = np.array([maps[c[0], 0] for c in cosets])
    require(np.all(ports[deck] == maps[:, ports]), "projection onto physical ports")
    require(np.all(deck[1] != np.arange(24)), "central address exchange")
    for action in [marker, deck]:
        require(np.all(action[mul] == action[:, action]), "permutation composition")
    return maps, matrices, points, vertices, mul, perpendicular, deck, marker, ports


def spaces(deck, marker, ports, points, require_transitive=True):
    """Columns are antisymmetric tip pairs, with an optional neutral label."""
    same = [(a, b, 0) for a, b in combinations(range(24), 2) if ports[a] == ports[b]]
    edges = [
        (a, b, 0)
        for a, b in combinations(range(24), 2)
        if abs(points[ports[a]] @ points[ports[b]] - 1 / np.sqrt(5)) < TOL
    ]
    flagged = [(a, b, k) for a, b, _ in same for k in range(5)]
    require([len(same), len(edges), len(flagged)] == [12, 120, 60], "orbits")
    for name, labels in [
        ("one_port", same),
        ("marked_port", flagged),
        ("adjacent_ports", edges),
    ]:
        index = {key: i for i, key in enumerate(labels)}
        n = len(labels)
        dst = np.zeros((120, n), int)
        sign = np.ones_like(dst)
        for g in range(120):
            for j, (a, b, k) in enumerate(labels):
                x, y = deck[g, [a, b]]
                dst[g, j] = index[
                    min(x, y), max(x, y), marker[g, k] if labels is flagged else 0
                ]
                sign[g, j] = 1 if x < y else -1
        if require_transitive:
            require(len(set(dst[:, 0])) == n, "transitivity")
        yield name, labels, dst, sign


def operator(dst, sign):
    n = dst.shape[1]
    action = np.zeros((120, n, n), dtype=np.int64)
    action[np.arange(120)[:, None], dst, np.arange(n)] = sign
    return action


def spin_filter(action, vertices, points, maps, perpendicular):
    """Choose sectors by the uniform turn sum before looking at the slow-axis response."""
    k = action[vertices].sum(axis=0)
    require(np.array_equal(k, k.T), "unweighted self-adjoint turn probe")
    eigen, transform = np.linalg.eigh(k)
    ground = transform[:, eigen - eigen[0] < TOL]
    require(np.max(abs(k @ ground - ground * eigen[0])) < TOL, "ground residual")
    rank = ground.shape[1]
    spectrum = Counter(round(float(x), 8) if abs(x) > TOL else 0.0 for x in eigen)
    out = {
        "spectrum": [[v, n] for v, n in sorted(spectrum.items())],
        "central_trace_per_basis": float(np.trace(action[1])) / action.shape[1],
        "rank_of_lowest_filter": rank,
    }
    if abs(eigen[0] + 3 * (1 + np.sqrt(5))) > TOL:
        return out
    u = ground.T @ action @ ground
    close(action @ ground, ground @ u, "invariant sector")
    ident = np.eye(rank)
    close(u[1], -ident, "central sign")
    close(u[1] @ u[1], ident, "two central turns")
    for a, b in perpendicular:
        close(u[a] @ u[b], -u[b] @ u[a], "perpendicular orders")
    # In an order-five lift the angular step is the negative of the short spin turn.
    cos = np.cos(np.pi / 5)
    sin = np.sin(np.pi / 5)
    q = u[vertices]
    close((q + q.transpose(0, 2, 1)) / 2, -cos * ident, "one-turn half-angle")
    axes = (q - q.transpose(0, 2, 1)) / (2j * sin)
    # The twelve calibrated sky axes are a tight frame. Invert their 12 by 3 matrix.
    close(points.T @ points, 4 * np.eye(3), "direction calibration")
    pauli = np.einsum("ai,ajk->ijk", points, axes) / 4
    close(np.einsum("ai,ijk->ajk", points, pauli), axes, "slow vector")
    for i in range(3):
        close(pauli[i].conj().T, pauli[i], "analyzer adjoint")
        close(pauli[i] @ pauli[i], ident, "binary analyzer")
        close(
            pauli[i] @ pauli[(i + 1) % 3],
            1j * pauli[(i + 2) % 3],
            "handed Pauli algebra",
        )
    for g in range(120):
        close(u[g] @ axes @ u[g].T, axes[maps[g]], "spatial analyzer covariance")
    probs = []
    for p, v in enumerate(points):
        transverse = np.cross(v, np.eye(3)[np.argmin(abs(v))])
        transverse /= np.linalg.norm(transverse)
        up = (ident + np.einsum("i,ijk->jk", transverse, pauli)) / 2
        down = ident - up
        for steps in (1, 2):
            arm = np.linalg.matrix_power(q[p], steps)
            flip = up @ arm.T @ down @ arm @ up
            expected = np.sin(steps * np.pi / 5) ** 2
            close(flip, expected * up, "flip probability on every accepted input")
            probs.append(float(np.trace(flip).real * 2 / rank))
    close(np.diag(ground @ ground.T), rank / action.shape[1], "localized herald")
    out.update(
        {
            "spatial_doublets": rank // 2,
            "full_turn": -1,
            "two_full_turns": 1,
            "orthogonal_order_minus_tests": len(perpendicular),
            "flip_at_72_and_144_degrees": [round(x, 12) for x in probs[:2]],
            "localized_acceptance": [rank, action.shape[1]],
        }
    )
    return out


def run():
    maps, matrices, points, vertices, mul, perpendicular, deck, marker, ports = group()
    exchange = json.loads((HERE / "exchange.json").read_bytes())

    def digest(path):
        return sha256(path.read_bytes()).hexdigest()

    require(
        exchange["protocol_sha256"] == digest(HERE / "PROTOCOL.md"), "changed protocol"
    )
    chars = characters(mul, vertices)
    a, b = chars
    close(
        ((a + np.sqrt(5) * b) / 2) ** 2 - 1,
        np.trace(matrices[:, :3, :3], axis1=1, axis2=2),
        "spatial trace",
    )
    close(
        (a - np.sqrt(5) * b) / 2,
        np.trace(matrices[:, 3:, 3:], axis1=1, axis2=2),
        "weak trace",
    )
    tests = {}
    labels0 = {}
    for name, labels, dst, sign in spaces(deck, marker, ports, points):
        labels0[name] = labels[0]
        act = operator(dst, sign)
        tests[name] = spin_filter(act, vertices, points, maps, perpendicular)
        rank = certify(mul, vertices, dst, sign, act, chars)
        expected = 0 if name == "one_port" else 4
        require(rank == expected, "two low spin copies")
        tests[name]["rank_each_conjugate_by_integers"] = rank
        symmetric = operator(dst, np.ones_like(sign))
        parallel = certify(mul, vertices, dst, np.ones_like(sign), symmetric, chars)
        require(parallel == (4 if name == "adjacent_ports" else 0), "symmetric control")
        tests[name]["symmetric_tips"] = spin_filter(
            symmetric, vertices, points, maps, perpendicular
        )
    # Ordinary port transport with the sheets carried unchanged.
    lookup = np.array([np.flatnonzero(ports == i) for i in range(12)])
    sheet = np.array([int(i == lookup[p, 1]) for i, p in enumerate(ports)])
    plain = lookup[maps[:, ports], sheet]
    require(np.all(plain[mul] == plain[:, plain]), "ordinary chart consistency")
    for name, labels, dst, sign in spaces(plain, marker, ports, points, False):
        require(
            np.all(dst[1] == np.arange(len(labels))) and np.all(sign[1] == 1),
            "ordinary centre",
        )
        require(
            np.all(dst[::2] == dst[1::2]) and np.all(sign[::2] == sign[1::2]),
            "centre trivial",
        )
        tests[name]["ordinary_sheet_transport_full_turn"] = 1
    return {
        "release": exchange["release"],
        "manifest_sha256": exchange["manifest_sha256"],
        "exchange_sha256": digest(HERE / "exchange.json"),
        "chart_sha256": digest(lifts.CERT),
        "native": strict_reference(exchange, matrices, vertices),
        "rotation_probes": tests,
        "projector_x_at_72_degrees": {
            "slow": "-(1+sqrt(5))/4",
            "weak": "(sqrt(5)-1)/4",
        },
        "ports_of_addresses": ports.tolist(),
        "vertex_permutations": deck[vertices].tolist(),
        "marker_permutations": marker[vertices].tolist(),
        "booked_arms": banks(exchange, vertices, deck, marker, labels0),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = run()
    out = HERE / "rotation.json"
    if parser.parse_args().write:
        out.write_text(json.dumps(data, indent=2) + "\n")
    else:
        require(data == json.loads(out.read_bytes()), "changed chart or response")
    print(
        "Checked two conjugate sectors, original references and all 12 fractional regions."
    )
