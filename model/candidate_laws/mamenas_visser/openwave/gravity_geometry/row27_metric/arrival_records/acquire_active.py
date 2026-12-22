"""Collect receiver features on the three pure active source pairs and two controls."""

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from zipfile import ZipFile

from acquire import (
    HERE,
    NATIVE,
    HORIZON,
    add,
    bridge_info,
    digest,
    inputs,
    np,
    quiet_board,
)

DESIGN = "dde9c934853254e8d46aa9af829e8a39ff2145e4f286439d02f21636b7e5f867"


def collect(work, dest, threads):
    if digest((HERE / "ACTIVE.md").read_bytes()) != DESIGN:
        raise ValueError("Changed private-decoder protocol")
    room, seam, home, collar, remote = inputs()
    _, bridge = bridge_info(room)
    board = quiet_board(work, room, seam)
    source = work / "observed.cpp"
    exe = work / "observed"
    subprocess.run(
        [
            "patch",
            "-s",
            "-o",
            str(source),
            str(NATIVE / "propagation.cpp"),
            str(HERE / "observer.patch"),
        ],
        check=True,
    )
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-ffp-contract=off",
            "-pthread",
            "-I",
            str(HERE),
            str(source),
            "-o",
            str(exe),
        ],
        check=True,
    )
    ones = np.array([x.bit_count() for x in range(256)], dtype=np.uint8)
    spec = dict(design_sha256=DESIGN, board_sha256=board, jobs={})
    with ZipFile(dest, "w") as z:
        for d in (0, 1):
            sender, receiver = (remote, home) if d else (home, remote)
            for code, cut in ((4, 0), (5, 0), (7, 0), (6, 0), (4, 1)):
                for bank in (0, 1):
                    for release in (0, 1):
                        n = 2048
                        seed = (
                            737889148
                            + 108721 * bank
                            + 8191 * d
                            + 613 * code
                            + 97 * cut
                            + 17 * release
                        )
                        key = f"d{d}-c{code}-b{cut}-k{bank}-r{release}"
                        (work / "jobs").write_text(
                            f"next 5 {code} {collar} 0 {n} {HORIZON} {seed}\n"
                        )
                        cmd = [
                            str(exe),
                            str(work / "board.bin"),
                            str(work / "jobs"),
                            str(work),
                            str(threads),
                            "1",
                            "0",
                            *map(str, seam),
                        ]
                        if release:
                            cmd.append(str(sender))
                        env = {
                            **os.environ,
                            "MV_WATCH_SENDER": str(sender),
                            "MV_WATCH_RECEIVER": str(receiver),
                            "MV_WATCH_PORT": str(bridge[1] if cut else -1),
                            "MV_WATCH_IDENTITY": "0",
                        }
                        subprocess.run(
                            cmd, env=env, check=True, stdout=subprocess.DEVNULL
                        )
                        original = np.fromfile(work / "next.raw", "<u2").reshape(
                            n, 2 + 8 * len(room["cell_ids"])
                        )
                        if not np.all(original[:, 0] == code - 4):
                            raise ValueError("changed source pair")
                        rec = np.fromfile(work / "next.watch", "u1").reshape(
                            n, 4 + 4 * HORIZON
                        )
                        local = rec[:, 4:].reshape(n, HORIZON, 4)
                        signs = (
                            ones[local[:, :, 0]]
                            + ones[local[:, :, 1]]
                            + ones[local[:, :, 2]]
                            + ones[local[:, :, 3] & 63]
                        )
                        pol = local[:, :, 3] >> 6
                        features = (
                            np.stack((signs, pol & 1, pol >> 1), axis=-1)
                            .reshape(n, 12, 8, 3)
                            .sum(axis=2, dtype=np.uint16)
                            .astype(np.uint8)
                        )
                        first = (
                            np.column_stack(
                                (
                                    rec[:, :2].copy().view("<u2").ravel(),
                                    original[:, 2 + receiver],
                                )
                            )
                            .astype("<u2")
                            .view(np.uint8)
                        )
                        add(
                            z,
                            key + "/records",
                            np.concatenate(
                                (first, features.reshape(n, 36)), axis=1
                            ).tobytes(),
                        )
                        add(z, key + "/words", local[:8].tobytes())
                        spec["jobs"][key] = dict(
                            count=n,
                            seed=seed,
                            direction=d,
                            source_code=code,
                            bridge=cut,
                            bank=bank,
                            release=release,
                            all_local_words_sha256=digest(local.tobytes()),
                        )
        add(
            z,
            "protocol.json",
            (json.dumps(spec, sort_keys=True, separators=(",", ":")) + "\n").encode(),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--threads", type=int, default=4)
    a = p.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        generated = work / "active.zip"
        collect(work, generated, a.threads)
        f = HERE / "active-records.zip"
        if a.write:
            shutil.copyfile(generated, f)
        elif digest(generated.read_bytes()) != digest(f.read_bytes()):
            raise ValueError("Changed held receiver words")
        print(f.name, digest(generated.read_bytes()))
