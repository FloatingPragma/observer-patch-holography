"""Materialize the three oriented gateway bytes of each paper-defined screen cell."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import sys
import zlib

import numpy as np


def digest(path):
    with path.open("rb") as stream:
        from hashlib import file_digest

        return file_digest(stream, "sha256").hexdigest()


def check_receipt(path, value):
    """Check an existing archive in place, or create the receipt for a fresh run."""
    if path.exists():
        if json.loads(path.read_text()) != value:
            raise ValueError(f"Recorded receipt differs: {path}")
    else:
        with path.open("x") as f:
            f.write(json.dumps(value, indent=2) + "\n")


def base(sim):
    sys.path.insert(0, str(sim.resolve()))
    from oph_model_sim import bigboard

    return bigboard._level0()[2:]


def neighbors(root, level, first, stop):
    """The oriented (neighbor, reciprocal slot) table, recursively in native face order."""
    if not level:
        return root[0][first:stop], root[1][first:stop]
    start, end = first // 4, (stop + 3) // 4
    g, s = neighbors(root, level - 1, start, end)
    c = 4 * np.arange(start, end, dtype=np.int32)
    ns = s.astype(np.int32)
    other = np.empty((len(c), 4, 3), np.int32)
    back = np.empty((len(c), 4, 3), np.uint8)
    for j in range(3):
        other[:, j, 1], back[:, j, 1] = c + 3, (j + 2) % 3
        other[:, 3, (j + 2) % 3], back[:, 3, (j + 2) % 3] = c + j, 1
        other[:, j, 0], back[:, j, 0] = 4 * g[:, j] + (ns[:, j] + 1) % 3, 2
        other[:, (j + 1) % 3, 2], back[:, (j + 1) % 3, 2] = 4 * g[:, j] + ns[:, j], 0
    cut = slice(first - 4 * start, stop - 4 * start)
    return other.reshape(-1, 3)[cut], back.reshape(-1, 3)[cut]


def decode_archive(block, meta, size, root, start):
    if len(block) != meta["bytes"] or sha256(block).hexdigest() != meta["sha256"]:
        raise ValueError(f"Source shard digest mismatch: {meta['file']}")
    frame = 4096
    offsets = np.frombuffer(block, dtype="<u4", count=(size + frame - 1) // frame + 1)
    if (
        offsets[0] != offsets.nbytes
        or offsets[-1] != len(block)
        or np.any(offsets[:-1] >= offsets[1:])
    ):
        raise ValueError("Invalid geometry source frame offsets")
    output = np.empty((size, 3), np.uint8)
    expected, _ = neighbors(root, 13, start, start + size)
    for i, (a, b) in enumerate(zip(offsets[:-1], offsets[1:], strict=True)):
        rows = np.frombuffer(zlib.decompress(block[int(a) : int(b)]), np.uint8).reshape(
            -1, 48
        )
        cut = slice(i * frame, min(size, (i + 1) * frame))
        actual = rows[:, 32:44].copy().view("<u4")
        if not np.array_equal(actual, expected[cut]):
            raise ValueError("Input geometry differs from the geodesic tower")
        output[cut] = rows[:, 44:47]
    return output


def extract(source, out, root):
    m = json.loads((source / "manifest.json").read_text())
    if (m["format"], m["level"], m["observers_per_frame"], m["row_bytes"]) != (
        "oph.strict.history.v1",
        13,
        4096,
        48,
    ):
        raise ValueError("Unsupported geometry source")
    stride = m["observers_per_shard"]
    target = out / "L13.gates"
    partial = target.with_suffix(".gates.tmp")
    if target.exists() or partial.exists():
        raise FileExistsError(target)
    with partial.open("xb") as stream, ThreadPoolExecutor(4) as pool:
        pending = []
        for i, shard in enumerate(m["shards"]):
            start = i * stride
            packed = (source / shard["file"]).read_bytes()
            pending.append(
                pool.submit(
                    decode_archive,
                    packed,
                    shard,
                    min(stride, m["observers"] - start),
                    root,
                    start,
                )
            )
            if len(pending) >= 4:
                stream.write(pending.pop(0).result())
            if i % 128 == 0:
                print("geometry shards", i, "/", len(m["shards"]), flush=True)
        for task in pending:
            stream.write(task.result())
    if partial.stat().st_size != 3 * 20 * 4**13:
        raise ValueError("Incomplete sphere")
    partial.rename(target)
    return {
        "input_manifest_sha256": digest(source / "manifest.json"),
        "verified_input_shards": len(m["shards"]),
        "all_neighbor_ids_equal_native_tower": True,
        "input_fields": "uint32 neighbor IDs and three gateway bytes only",
    }


def native(level, out, sim):
    """Produce the exact native board with the simulator, scoring gates in chunks."""
    sys.path.insert(0, str(sim.resolve()))
    from oph_model_sim import bigboard

    # The full board builder is used up to L11. L12 centre rows are computed
    # from L11 face corners and shared midpoints, so its fine mesh fits on a laptop.
    if level < 12:
        board = bigboard.compose(level, chunk=1 << 16, workers=3)
        port, nbr, slot = (board[k] for k in ("port", "nbr", "nslot"))
        gates = port | (port[nbr, slot] << 4)
        target = out / f"L{level}.gates"
        with target.open("xb") as stream:
            stream.write(gates)
        return {"clashes": board["clash_cells"], "fragile": board["fragile_seam_ends"]}
    if level != 12:
        raise ValueError("Use the canonical L13 geometry archive")
    from oph_model_sim import boards

    workers, chunk = 4, 1 << 15
    vertices, faces, _, unused = bigboard.tower(11, chunk, workers)
    del _, unused
    n = 20 * 4**level
    temp = out / "L12.centres.work"
    with temp.open("xb") as stream:
        stream.truncate(24 * n)
    centres = np.memmap(temp, "<f8", mode="r+", shape=(n, 3))

    def fine_centres(a, b):
        # Match tower._refine, including the two clean steps at the fine level.
        v = vertices[faces[a:b]]
        m = v + v[:, (1, 2, 0)]
        m /= np.sqrt(np.einsum("ijk,ijk->ij", m, m))[:, :, None]
        v = boards._clean(boards._clean(v.reshape(-1, 3))).reshape(-1, 3, 3)
        m = boards._clean(boards._clean(m.reshape(-1, 3))).reshape(-1, 3, 3)
        dst = centres[4 * a : 4 * b].reshape(-1, 4, 3)
        for k in range(3):
            dst[:, k] = v[:, k] + m[:, k] + m[:, (k - 1) % 3]
        dst[:, 3] = m[:, 0] + m[:, 1] + m[:, 2]
        dst /= np.linalg.norm(dst, axis=2, keepdims=True)

    bigboard._map(fine_centres, len(faces), chunk, workers)
    vertices = faces = None
    centres.flush()
    root = base(sim)
    port = np.empty((n, 3), np.uint8)

    def choose(a, b):
        nbr, _ = neighbors(root, level, a, b)
        # _scores expects local centre rows followed by arbitrary neighbor rows.
        points = np.concatenate((centres[a:b], centres[nbr.ravel()]))
        local_index = len(nbr) + np.arange(nbr.size, dtype=np.int32).reshape(-1, 3)
        scores = bigboard._scores(points, local_index, 0, len(nbr))
        rounded = scores.astype(np.float32)
        best = rounded.argmax(axis=1)
        ports = best.reshape(-1, 3)
        if np.any(
            (ports[:, 0] == ports[:, 1])
            | (ports[:, 1] == ports[:, 2])
            | (ports[:, 2] == ports[:, 0])
        ):
            raise ValueError("A port clash needs the native full-board assignment")
        port[a:b] = ports
        return bigboard._fragile(scores, rounded, best)

    print("level 12 centres complete", flush=True)
    fragile = sum(bigboard._map(choose, n, chunk, workers))
    centres = None
    temp.unlink()
    target = out / "L12.gates"
    partial = target.with_suffix(".gates.tmp")
    with partial.open("xb") as stream:
        for a, b in bigboard._rows(n, 1 << 18):
            nbr, slot = neighbors(root, level, a, b)
            stream.write(port[a:b] | (port[nbr, slot] << 4))
    partial.rename(target)
    return {"clashes": 0, "fragile": fragile, "parent_level": 11}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("level", type=int)
    ap.add_argument("out", type=Path)
    ap.add_argument("--sim", type=Path, required=True)
    ap.add_argument("--archive", type=Path)
    args = ap.parse_args()
    root = base(args.sim)
    result = (
        extract(args.archive, args.out, root)
        if args.archive
        else native(args.level, args.out, args.sim)
    )
    path = args.out / f"L{args.level}.gates"
    result.update(
        level=args.level,
        cells=20 * 4**args.level,
        sha256=digest(path),
        bytes=path.stat().st_size,
    )
    path.with_suffix(".geometry.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result), flush=True)
