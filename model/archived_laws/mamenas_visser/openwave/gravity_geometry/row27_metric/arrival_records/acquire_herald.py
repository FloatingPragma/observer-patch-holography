"""Run the local two-port herald before releasing the private material signal."""

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from zipfile import ZipFile

from acquire import HERE, NATIVE, HORIZON, add, digest, inputs, np, quiet_board

DESIGN_SHA = "5e5deeeece7fa6b1cbd2318ce69d1dc2bd6e2e5d93c4e94f5ca891a073d6e3a5"


def native(work, dest, threads):
    if digest((HERE / "HERALD.md").read_bytes()) != DESIGN_SHA:
        raise ValueError("Herald protocol changed")
    room, seam, home, collar, remote = inputs()
    board = quiet_board(work, room, seam)
    previous = NATIVE / "propagation.cpp"
    for name in ("observer", "herald"):
        changed = work / (name + ".cpp")
        subprocess.run(
            [
                "patch",
                "-s",
                "-o",
                str(changed),
                str(previous),
                str(HERE / (name + ".patch")),
            ],
            check=True,
        )
        previous = changed
    exe = work / "chamber"
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-ffp-contract=off",
            "-pthread",
            "-I",
            str(HERE),
            str(previous),
            "-o",
            str(exe),
        ],
        check=True,
    )
    spec = {
        "design_sha256": DESIGN_SHA,
        "board_sha256": board,
        "probe_patch_sha256": digest((HERE / "herald.patch").read_bytes()),
        "reference_edges": [[0, 1], [4, 5]],
        "repeats_per_port": 20,
        "jobs": {},
    }
    with ZipFile(dest, "w") as z:
        for direction in (0, 1):
            sender, receiver = (remote, home) if direction else (home, remote)
            env = {
                **os.environ,
                "MV_WATCH_SENDER": str(sender),
                "MV_WATCH_RECEIVER": str(receiver),
                "MV_WATCH_PORT": "-1",
                "MV_WATCH_IDENTITY": "0",
            }
            if not direction:
                measured = subprocess.check_output(
                    [str(exe), str(work / "board.bin"), "-", "-", "1"],
                    env={**env, "MV_HERALD_CALIBRATION": "1"},
                    text=True,
                )
                spec["native_middle_reference_probabilities"] = [
                    float(v) for v in measured.split()
                ]
            for source in (8, 9):
                for release in (0, 1):
                    key = f"d{direction}-c{source}-r{release}"
                    n = 8192
                    seed = 95721803 + 100003 * direction + 8191 * source + 23 * release
                    (work / "jobs").write_text(
                        f"next 5 {source} {collar} 0 {n} {HORIZON} {seed}\n"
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
                    subprocess.run(cmd, env=env, check=True, stdout=subprocess.DEVNULL)
                    src = np.fromfile(work / "next.raw", "<u2").reshape(
                        n, 2 + 8 * len(room["cell_ids"])
                    )
                    rec = np.fromfile(work / "next.watch", "u1").reshape(
                        n, 4 + 4 * HORIZON
                    )
                    status = np.fromfile(work / "next.herald", "<u2")
                    local_first = rec[:, :2].copy().view("<u2").ravel()
                    table = np.column_stack(
                        (
                            status,
                            src[:, 0],
                            local_first,
                            src[:, 2 + receiver],
                            src[:, 2 + 4 * len(room["cell_ids"]) + receiver],
                            src[:, 2 + 5 * len(room["cell_ids"]) + receiver],
                        )
                    ).astype("<u2")
                    add(z, key, table.tobytes())
                    spec["jobs"][key] = dict(
                        count=n,
                        seed=seed,
                        direction=direction,
                        collar=source,
                        release=release,
                    )
        add(
            z,
            "protocol.json",
            (json.dumps(spec, sort_keys=True, separators=(",", ":")) + "\n").encode(),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        result = work / "herald.zip"
        native(work, result, args.threads)
        file = HERE / "herald-records.zip"
        if args.write:
            shutil.copyfile(result, file)
        elif digest(file.read_bytes()) != digest(result.read_bytes()):
            raise ValueError("Different observer herald or arrival records.")
        print(file.name, digest(result.read_bytes()))
