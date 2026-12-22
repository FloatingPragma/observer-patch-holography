"""Acquire long-distance records on an exact marginal of the level-six formation law."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from apparatus import HERE, SEAMS, AGES, digest, energy_lines, rotations
from formation import input_file
from long_geometry import survey


def export_board(folder, room, global_sector, seam=(0, 1), archived=True):
    ids = np.array(room["cell_ids"])
    c = len(ids)
    sect = global_sector.reshape(-1, 12)[ids].ravel()
    intra = np.array(
        [[(12 * j + p, 12 * j + q, 12 * p + q) for j in range(c)] for p, q in SEAMS],
        np.int32,
    )
    ext = np.array(room["local_edges"], np.int32)
    ext = np.c_[ext, (ext[:, 0] % 12) * 12 + ext[:, 1] % 12].astype(np.int32)
    rows = np.r_[intra.reshape(-1, 3), np.tile(ext, (4, 1))]
    num = len(rows)
    ni = 30 * c
    idx = np.arange(num, dtype=np.int32)
    order = np.array([idx, np.r_[idx[:ni].reshape(30, c)[::-1].ravel(), idx[ni:]]])
    matrix = np.zeros((144, 9, 2, 3, 3))
    for code in set(rows[:, 2]):
        matrix[code] = rotations(*map(int, divmod(code, 12)))
    gamma, eigen = energy_lines(seam)
    np.testing.assert_allclose(gamma, energy_lines((0, 1))[0], atol=1e-13, rtol=0)
    if not archived:
        cuts = [np.tile([1.0, 0.0, 0.0], (12 * c, 1))] * 3
    else:
        cuts = archived_material(ids, sect, ext, order, rows, matrix)
    with (folder / "board.bin").open("wb") as f:

        def emit(v, typ):
            f.write(np.asarray(v, dtype=typ).tobytes())

        emit([c, num], "<i4")
        emit(rows, "<i4")
        emit(order, "<i4")
        emit(matrix, "<f8")
        emit(np.c_[eigen.real, eigen.imag], "<f8")
        for _ in (0, 1):
            emit(sect, "u1")
            for v in cuts:
                emit(np.c_[v, np.zeros_like(v)], "<f8")
    return digest(folder / "board.bin")


def archived_material(ids, sect, ext, order, rows, matrix):
    c = len(ids)
    originals = []
    gates = np.fromfile(input_file("L6.gates"), np.uint8).reshape(-1, 3)[ids] & 15
    for epoch in (0, 1):
        suffix = "" if epoch == 0 else "2"
        nbytes = 9 if epoch == 0 else 7
        raw = np.fromfile(input_file("L6.internal" + suffix), np.uint8).reshape(
            -1, nbytes
        )[ids]
        start = 2 if epoch == 0 else 0
        word = raw[:, start : start + 4].astype(np.uint64) @ (
            256 ** np.arange(4, dtype=np.uint64)
        )
        marks = ((word[:, None] >> np.arange(30, dtype=np.uint64)) & 1).T.ravel()
        gates_word = (
            np.fromfile(input_file("L6.external" + suffix), np.uint8).reshape(-1, 3)[
                ids
            ]
            & 15
        )
        hits = np.array(
            [
                gates_word[a // 12, np.flatnonzero(gates[a // 12] == a % 12).item()]
                for a, _, _ in ext
            ]
        )
        originals.append(
            np.r_[marks, ((hits[None, :] >> np.arange(4)[:, None]) & 1).ravel()].astype(
                bool
            )
        )
    rng = np.random.default_rng(874923 + int(ids[0]))
    stock = np.zeros((12 * c, 3))
    stock[:, 0] = 1
    cuts = []
    for age in range(max(AGES) + 1):
        if age in AGES:
            cuts.append(stock.copy())
        if age == max(AGES):
            break
        for j in order[age % 2]:
            a, b, code = rows[j]
            prob = (
                0.5
                if sect[a] != sect[b]
                else np.clip((1 - float(stock[a] @ stock[b]) ** 2) / 2, 0, 0.5)
            )
            action = originals[age][j] if age < 2 else rng.random() < prob
            if action:
                assert prob > 1e-13
                for k in (a, b):
                    stock[k] = matrix[code, 8, sect[k]] @ stock[k]
    return cuts


def comparisons(i):
    jobs = []
    for age in AGES:
        jobs.append((f"primary_{age}", 0, 1, age, 256))
    jobs += [
        ("blank", 0, 0, 0, 32),
        ("no_repair", 0, 3, 0, 96),
        ("polar", 0, 2, 0, 256),
        ("opposite_host", 4, 1, 0, 256),
    ]
    for name, env in [("incumbent", 1), ("archived", 2)]:
        for age in AGES:
            for mode in (0, 1):
                jobs.append((f"{name}_{age}_{mode}", env, mode, age, 256))
    if i == 0:
        for j in range(4):
            jobs.append((f"cap_{j}", 5, j + 4, 0, 256))
        for j in (8, 9):
            jobs.append((f"mixture_{j}", 5, j, 0, 2048))
    return jobs


def acquire(tmp, write, threads):
    sector, discovery, rooms = survey()
    if len(rooms) != 3:
        raise ValueError("Expected three development paths")
    exe = tmp / "propagation"
    subprocess.run(
        [
            "c++",
            "-O3",
            "-std=c++17",
            "-ffp-contract=off",
            "-pthread",
            str(HERE / "propagation.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )
    receipts = {}
    manifest = dict(
        ruler=discovery,
        rooms=rooms,
        design_sha256=digest(HERE / "LONG_SIGNAL.md"),
        jobs={},
    )
    for i, room in enumerate(rooms):
        sub = tmp / f"c{i}"
        sub.mkdir(exist_ok=True)
        room["material_input_sha256"] = export_board(sub, room, sector)
        c = len(room["cell_ids"])
        jobs = comparisons(i)
        rows = []
        for j, (label, env, mode, age, reps) in enumerate(jobs):
            tag = f"c{i}_{label}"
            seed = 7652081 + 5801 * i + 41 * j
            rows.append((tag, env, mode, room["source"], age, reps, 256, seed))
        path = sub / "jobs.txt"
        path.write_text("".join(" ".join(map(str, row)) + "\n" for row in rows))
        subprocess.run(
            [
                str(exe),
                str(sub / "board.bin"),
                str(path),
                str(sub),
                str(threads),
                "1",
                str(room["incumbent"]),
            ],
            check=True,
        )
        for tag, env, mode, src, age, reps, hor, seed in rows:
            raw = np.fromfile(sub / (tag + ".raw"), dtype="<u2").reshape(
                reps, 2 + 8 * c
            )
            receipts[tag] = raw
            manifest["jobs"][tag] = dict(
                replicates=reps,
                seed=seed,
                raw_sha256=hashlib.sha256(raw.tobytes()).hexdigest(),
            )
    with_m = HERE / "long_acquisition.json"
    dat = HERE / "long_records.npz"
    if write:
        with_m.write_text(json.dumps(manifest, indent=2) + "\n")
        np.savez_compressed(dat, **receipts)
    else:
        assert manifest == json.loads(with_m.read_text())
        with np.load(dat) as reference:
            assert set(reference) == set(receipts)
            for k, v in receipts.items():
                np.testing.assert_array_equal(v, reference[k])
    print(
        "Reproduced all native long-range observer records and the independent gateway survey.",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--scratch", type=Path)
    p.add_argument("--threads", type=int, default=4)
    args = p.parse_args()
    if args.scratch:
        args.scratch.mkdir(exist_ok=True, parents=True)
        acquire(args.scratch, args.write, args.threads)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            acquire(Path(tmp), args.write, args.threads)
