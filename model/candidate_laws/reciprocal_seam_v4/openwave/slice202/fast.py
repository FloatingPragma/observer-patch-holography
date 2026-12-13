"""Native L202 angular certificate on one depth-16 parent patch."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

from model.experiments.mamenas_visser_formation.lss202_geometry import (
    topology as native,
)

C = native.check
DEPTH = 16
WIDTH = 2**DEPTH
MASK = WIDTH * WIDTH - 1
CENTER = 56601947985446557142046047589214066294664252941931586740751162929564500292164119447400570899889168912278343529357548623758
HERE = Path(__file__).resolve().parent


def need(ok, why):
    if not ok:
        raise ValueError(why)


def inflate(v, radius):
    return tuple((lo - radius, hi + radius) for lo, hi in v)


def angular(cfg, center, radius):
    """Enclose all orientations, including every endpoint's outside neighbour."""
    need(center == CENTER and 0 <= radius <= 14048, "Unsupported registered patch")
    triangle = np.eye(3, dtype=int) * WIDTH
    for i in reversed(range(DEPTH)):
        k = (center >> (2 * i)) & 3
        m = (triangle + np.roll(triangle, -1, axis=0)) // 2
        triangle = m if k == 3 else np.stack([triangle[k], m[k], m[k - 1]])
    need(
        int(triangle.min()) >= (radius + 2) // 2,
        "Patch could reach the ancestor boundary",
    )
    sphere = native.GatewaySphere(cfg)
    corners = sphere.triangle(202 - DEPTH, center >> (DEPTH * 2))
    base = corners[0]
    cap = C.S >> 180
    for v in corners:
        need(C.norm(C.sub(v, base))[1] < cap, "Ancestor cap exceeded")
    # Normalizing any convex average inside the cap adds <= cap^2/2.
    # Sixteen midpoint refinements plus the centroid are covered on each side.
    delta_error = (DEPTH + 1) * (C.S >> 360)
    normal = inflate(base, cap)
    lo, hi = normal[2]
    if 10 * max(abs(lo), abs(hi)) <= 9 * C.S:
        ref = C.ZERO, C.ZERO, C.ONE
    elif lo * hi > 0 and 10 * min(abs(lo), abs(hi)) > 9 * C.S:
        ref = C.ONE, C.ZERO, C.ZERO
    else:
        raise ArithmeticError("Unresolved tangent frame")
    tx = C.unit(C.cross(ref, normal))
    ty = C.cross(normal, tx)
    ports = []
    gaps = []
    for s in (1, -1):
        row = []
        for j in range(3):
            a, b, c = corners[j], corners[(j + 1) % 3], corners[(j + 2) % 3]
            axis = C.sub(C.add(a, b), C.add(c, c))
            den = (3 * WIDTH * C.S,) * 2
            delta = inflate(
                tuple(C.divided(z if s == 1 else C.neg(z), den) for z in axis),
                delta_error,
            )
            length = C.norm(delta)
            need(length[0] > 0, "Unresolved centre distance")
            unit = tuple(C.divided(x, length) for x in delta)
            direction = C.dot(unit, tx), C.dot(unit, ty), C.neg(C.half(length))
            # Subtract port vectors before the dot product. The radial part
            # of two equal tangent projections can decide the strict label.
            best, winner = max(
                (
                    min(
                        C.dot(direction, C.sub(v, w))[0]
                        for i, w in enumerate(sphere.vertices)
                        if i != h
                    ),
                    h,
                )
                for h, v in enumerate(sphere.vertices)
            )
            need(best > 0, "No certified unique maximum")
            row.append(winner)
            gaps.append(best)
        need(len(set(row)) == 3, "Distinctness constraint requires a joint assignment")
        ports.append(row)
    return dict(
        depth=DEPTH,
        ancestor=str(center >> (2 * DEPTH)),
        base=str(center & ~MASK),
        center_minimum=int(triangle.min()),
        cap_exponent=-180,
        ports=ports,
        minimum_score_gap=str(min(gaps)),
        score_gap_scale_bits=C.BITS,
    )


def roots():
    data = json.loads((C.HERE / "inputs.json").read_bytes())
    return dict(
        root_neighbor=data["root_neighbors"],
        root_reciprocal_slot=data["root_reverse_slots"],
    )


def label(proof, key):
    sign = angle = 0
    for _ in range(DEPTH):
        key, digit = divmod(key, 4)
        sign ^= int(digit == 3)
        angle += min(2, digit)
    return tuple(proof["ports"][sign][(angle + j) % 3] for j in range(3))


def validate(board, proof):
    n = len(board.distance)
    radius = board.meta["radius"]
    keys = board.address_suffixes.view(">u4").ravel()
    table = np.array(
        [
            [row[(angle + j) % 3] for j in range(3)]
            for row in proof["ports"]
            for angle in range(3)
        ],
        dtype=np.uint8,
    )
    parts = np.arange(65536, dtype=np.uint32)
    sign = np.zeros_like(parts)
    angle = np.zeros_like(parts)
    for _ in range(8):
        sign ^= (parts % 4) == 3
        angle += np.minimum(parts % 4, 2)
        parts //= 4
    need(n == 1 + 3 * radius * (radius + 1) // 2, "Wrong owner count")
    need(int(keys[0]) <= CENTER & MASK <= int(keys[-1]), "Missing centre")
    step = 1 << 19
    edges = 0
    for i in range(0, n, step):
        sl = slice(i, min(i + step, n))
        rows = np.arange(i, sl.stop, dtype=np.int32)
        k = keys[sl]
        a, b = k >> 16, k & 65535
        idx = (sign[a] ^ sign[b]) * 3 + (angle[a] + angle[b]) % 3
        need(
            np.array_equal(board.ports[sl], table[idx]), "Unexpected angular assignment"
        )
        need((i == 0 or keys[i - 1] < k[0]) and np.all(k[:-1] < k[1:]), "Unsorted keys")
        d = board.distance[sl]
        need(
            np.all((d >= 0) & (d <= radius))
            and np.array_equal(d == 0, k == (CENTER & MASK)),
            "Bad level",
        )
        toward = d == 0
        for j in range(3):
            peer = board.neighbors[sl, j]
            back = board.reverse_slots[sl, j]
            valid = peer >= 0
            need(np.all((peer >= -1) & (peer < n)) and np.all(back < 3), "Port index")
            need(np.all(valid | (d == radius)), "Interior hole")
            edges += int(np.count_nonzero(valid))
            target = peer[valid]
            old = rows[valid]
            slot = back[valid]
            need(
                np.all(old != target)
                and np.array_equal(board.neighbors[target, slot], old)
                and np.all(board.reverse_slots[target, slot] == j),
                "Non-reciprocal edge",
            )
            other = board.distance[target]
            need(np.all(abs(other - d[valid]) <= 1), "Inconsistent ring")
            toward[valid] |= other < d[valid]
        need(np.all(toward), "No route to centre")
    need(
        edges == 9 * radius * radius // 2
        if radius % 2 == 0
        else edges % 2 == 0,
        "Edge count",
    )
    return edges // 2


def build(cfg, center, radius, output, compare):
    need(sys.byteorder == "little", "Need little-endian host")
    start = perf_counter()
    proof = angular(cfg, center, radius)
    compiled = HERE / "fast.cpp"
    inputs = native.source_fingerprints()
    for p in (Path(__file__), compiled):
        inputs[p.name] = sha256(p.read_bytes()).hexdigest()
    with TemporaryDirectory(dir=output.parent) as folder:
        folder = Path(folder)
        exe = folder / "graph"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++17",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(compiled),
                "-o",
                str(exe),
            ],
            check=True,
        )
        numbers = [center & MASK, radius, *proof["ports"][0], *proof["ports"][1]]
        proc = subprocess.run(
            [str(exe.resolve())],
            cwd=folder,
            input=" ".join(map(str, numbers)),
            capture_output=True,
            text=True,
        )
        need(
            proc.returncode == 0, f"Native graph failed {proc.returncode} {proc.stderr}"
        )
        n = int(proc.stdout)

        def array(name, kind, shape):
            f = folder / name
            need(
                f.stat().st_size == np.prod(shape) * np.dtype(kind).itemsize,
                "Geometry file size",
            )
            return np.memmap(f, dtype=kind, mode="r", shape=shape)

        meta = dict(
            schema=native.SCHEMA,
            level=202,
            center=str(center),
            radius=radius,
            address_base=proof["base"],
            protocol=sha256(native.payload_bytes(cfg)).hexdigest(),
            sources=inputs,
            score_gap_scale_bits=C.BITS,
            minimum_score_gap=proof["minimum_score_gap"],
            method="L202 depth-16 normalized midpoint cap and packed native peer recurrence v1",
            certificate=proof,
        )
        board = native.Topology(
            meta,
            array("keys", "|u1", (n, 4)),
            array("distance", "<i4", (n,)),
            array("neighbors", "<i4", (n, 3)),
            array("reverse", "|u1", (n, 3)),
            array("ports", "|u1", (n, 3)),
        )
        prepared = perf_counter()
        edges = validate(board, proof)
        checked = perf_counter()
        need(0 <= compare <= n, "Bad reference sample")
        if compare:
            gate = native.certified_gateways(cfg, 202)
            for i in np.linspace(0, n - 1, compare, dtype=int):
                owner = int(proof["base"]) + int.from_bytes(
                    board.address_suffixes[i], "big"
                )
                need(
                    tuple(board.ports[i]) == gate(owner),
                    "Archived port assignment mismatch",
                )
                for slot in range(3):
                    peer, back = native.peer(cfg, 202, owner, slot)
                    idx = int(board.neighbors[i, slot])
                    need(board.reverse_slots[i, slot] == back, "Archived slot mismatch")
                    if idx >= 0:
                        need(
                            peer
                            == int(proof["base"])
                            + int.from_bytes(board.address_suffixes[idx], "big"),
                            "Archived neighbour mismatch",
                        )
        compared = perf_counter()
        digest = board.digest()
        with output.open("wb") as out:
            np.savez(
                out,
                metadata=np.frombuffer(native.payload_bytes(meta), dtype=np.uint8),
                digest=np.array(digest),
                **{name: getattr(board, name) for name in native.ARRAYS},
            )
        return dict(
            owners=n,
            edges=edges,
            workers=1,
            new_certificates=n,
            reused_certificates=0,
            graph_seconds=prepared - start,
            verification_seconds=checked - prepared,
            reference_comparison_seconds=compared - checked,
            archived_certificates_compared=compare,
            total_seconds=perf_counter() - start,
            archive_bytes=output.stat().st_size,
            digest=digest,
            minimum_score_gap_lower_binary_exponent=int(
                proof["minimum_score_gap"]
            ).bit_length()
            - 1
            - C.BITS,
            method=meta["method"],
            sources=inputs,
            certificate=proof,
        )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("protocol", type=Path)
    cli.add_argument("center", type=int)
    cli.add_argument("radius", type=int)
    cli.add_argument("output", type=Path)
    cli.add_argument("--workers", type=int, default=1)
    cli.add_argument("--compare-reference", type=int, default=128)
    args = cli.parse_args()
    cfg = native.read_protocol(args.protocol)
    print(
        json.dumps(
            build(cfg, args.center, args.radius, args.output, args.compare_reference),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
