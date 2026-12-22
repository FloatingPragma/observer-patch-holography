"""Calibrate a material signal’s travel time on short segments and test five fresh long paths."""

import argparse
import hashlib
import json
import subprocess
import tempfile
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial.transform import Rotation
from apparatus import HERE, SEAMS, AGES, digest, rotations
from long_geometry import survey
from long_signal import export_board


def itinerary(room):
    ds = np.array(room["live_length"])
    s, t = room["source"], room["receiver"]
    path = [s]
    while s != t:
        options = np.flatnonzero((ds[s] == 1) & (ds[t] == ds[t, s] - 1))
        assert len(options) == 1
        s = int(options[0])
        path.append(s)
    return path


def short_board(room, members):
    # The original convention orients an external repair by *global* address.
    members = sorted(members, key=lambda i: room["cell_ids"][i])
    index = {k: i for i, k in enumerate(members)}
    edges = []
    for a, b in room["local_edges"]:
        if a // 12 in index and b // 12 in index:
            edges.append([12 * index[a // 12] + a % 12, 12 * index[b // 12] + b % 12])
    return dict(
        cell_ids=[room["cell_ids"][a] for a in members], local_edges=edges
    ), index


def choose_spectrum(room):
    path = itinerary(room)
    edges = np.array(room["local_edges"])
    out = []
    for p, q in SEAMS:
        R = rotations(p, q)[8, 0]
        rv = Rotation.from_matrix(R).as_rotvec()
        gamma = np.linalg.norm(rv)
        v = rv / gamma
        live_int = [
            edge for edge in SEAMS if 1 - (v @ rotations(*edge)[8, 0] @ v) ** 2 > 0.01
        ]
        assert len(live_int) > 0
        _, label = connected_components(
            coo_matrix(
                (np.ones(len(live_int)), np.array(live_int).T), shape=(12, 12)
            ).tocsr(),
            directed=False,
        )
        incoming = None
        visibility = []
        connected = True
        for a, b in zip(path, path[1:]):
            member = next((e for e in edges if set(e // 12) == {a, b}))
            e = member if member[0] // 12 == a else member[::-1]
            if incoming is not None:
                connected &= label[incoming] == label[e[0] % 12]
            else:
                connected &= (
                    label[p] == label[e[0] % 12] and label[q] == label[e[0] % 12]
                )
            rate = 1 - (v @ rotations(*map(int, member % 12))[8, 0] @ v) ** 2
            visibility.append(float(max(0.0, rate)))
            incoming = e[1] % 12
        out.append(
            dict(
                seam=[p, q],
                gamma=float(gamma),
                worst_gateway_response=min(visibility),
                all_internal=bool(connected),
                eligible=bool(connected and min(visibility) > 0.01),
            )
        )
    selected = next((v["seam"] for v in out if v["eligible"]), None)
    return out, selected


def run(tmp, write, threads):
    sector, ruler, rooms = survey(all_rooms=True)
    assert len(rooms) == 8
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
    arrays = {}
    meta = dict(
        design_sha256=digest(HERE / "LOCAL_RULER.md"),
        rooms=rooms,
        new_long_paths=ruler["selected_by_global_address"][3:],
        patches=[],
        jobs={},
    )

    def acquire(folder, room, jobs, seam=(0, 1)):
        folder.mkdir(exist_ok=True)
        export_board(folder, room, sector, seam, archived=False)
        lst = folder / "jobs.txt"
        lst.write_text("".join(" ".join(map(str, values)) + "\n" for values in jobs))
        subprocess.run(
            [
                str(exe),
                str(folder / "board.bin"),
                str(lst),
                str(folder),
                str(threads),
                "1",
                "0",
                *map(str, seam),
            ],
            stdout=subprocess.DEVNULL,
            check=True,
        )
        c = len(room["cell_ids"])
        for key, env, mode, src, age, n, h, seed in jobs:
            raw = np.fromfile(folder / (key + ".raw"), dtype="<u2").reshape(
                n, 2 + 8 * c
            )
            saved = raw[:, 2 : 2 + c].copy() if env == 6 else raw
            arrays[key] = saved
            meta["jobs"][key] = dict(
                seed=seed,
                replicates=n,
                sha256=hashlib.sha256(saved.tobytes()).hexdigest(),
            )

    for i, room in enumerate(rooms):
        path = itinerary(room)
        for j in range(1, len(path)):
            patch, index = short_board(
                room, path[max(0, j - 3) : min(len(path), j + 2)]
            )
            emit = index[path[max(0, j - 3)]]
            here = index[path[j]]
            previous = index[path[j - 1]]
            meta["patches"].append(
                dict(
                    room=i,
                    step=j,
                    from_index=previous,
                    to_index=here,
                    source_index=emit,
                    global_cells=patch["cell_ids"],
                    local_edges=patch["local_edges"],
                )
            )
            acquire(
                tmp / f"p{i}_{j}",
                patch,
                [
                    (
                        f"p{i}_{j}_{age}",
                        6,
                        1,
                        emit,
                        age,
                        512,
                        256,
                        30920000 + 23001 * i + 1031 * j + 41 * age,
                    )
                    for age in (0, 9)
                ],
            )
        if i >= 3:
            acquire(
                tmp / f"c{i}",
                room,
                [
                    (
                        f"c{i}_primary_{age}",
                        0,
                        1,
                        room["source"],
                        age,
                        256,
                        256,
                        40921000 + 23001 * i + 41 * age,
                    )
                    for age in AGES
                ],
            )
        print(
            "Verified short instruments for path", i + 1, "of", len(rooms), flush=True
        )
    census, seam = choose_spectrum(rooms[0])
    meta["cap_census"] = census
    meta["selected_spectral_seam"] = seam
    if seam:
        room = rooms[0]
        tasks = []
        for code in range(6):
            mode = code + 4
            n = 512 if mode < 8 else 4096
            tasks.append(
                (
                    f"calibrated_cap_{mode}",
                    5,
                    mode,
                    room["source"],
                    0,
                    n,
                    256,
                    5912841 + 839 * code,
                )
            )
        acquire(tmp / "cap", room, tasks, seam)
    result = HERE / "local_calibrations.npz"
    manifest = HERE / "local_calibrations.json"
    if write:
        np.savez_compressed(result, **arrays)
        manifest.write_text(json.dumps(meta, indent=2) + "\n")
    else:
        assert json.loads(manifest.read_text()) == meta
        with np.load(result) as prior:
            assert set(prior) == set(arrays)
            for k, a in arrays.items():
                np.testing.assert_array_equal(a, prior[k])
    print(
        "Verified the held long paths and independently selected cap spectrum.",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--scratch", type=Path)
    args = p.parse_args()
    if args.scratch:
        args.scratch.mkdir(exist_ok=True, parents=True)
        run(args.scratch, args.write, args.threads)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            run(Path(tmp), args.write, args.threads)
