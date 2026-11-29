"""Acquire observer words on the prepared native chamber and its one-port control."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import numpy as np

HERE = Path(__file__).resolve().parent
NATIVE = HERE.parents[1] / "native_signal"
sys.path.insert(0, str(NATIVE))
from independent_probe import inputs, quiet_board  # noqa: E402
from local_ruler import itinerary  # noqa: E402

DESIGN = "67e7bae77edd63e396cf99aad07ae0aa08d11f55970cedbe9ad5c0abc39a88e7"
HORIZON = 96


def digest(data):
    return hashlib.sha256(data).hexdigest()


def add(archive, name, data):
    info = ZipInfo(name)
    info.compress_type = ZIP_DEFLATED
    info.external_attr = 0o644 << 16
    archive.writestr(info, data)


def bridge_info(room):
    path = itinerary(room)
    left, right = path[2:4]
    matches = [
        (a, b) if a // 12 == left else (b, a)
        for a, b in room["local_edges"]
        if {a // 12, b // 12} == {left, right}
    ]
    if len(matches) != 1:
        raise ValueError("third link has multiple contacts")
    return path, matches[0]


def designs():
    for direction in (0, 1):
        for collar in (6, 8, 9):
            for bridge in (0, 1):
                for paired in (False, True):
                    for launch in (0, 1):
                        yield direction, collar, bridge, launch, paired, False
        for launch in (0, 1):
            yield direction, 6, 0, launch, False, True


def observe(work, output, threads):
    if digest((HERE / "DESIGN.md").read_bytes()) != DESIGN:
        raise ValueError("The prospectively fixed protocol differs.")
    room, seam, home, source, remote = inputs()
    path, bridge = bridge_info(room)
    board_hash = quiet_board(work, room, seam)
    with (work / "board.bin").open("rb") as board:
        cells, contacts = map(int, np.fromfile(board, "<i4", count=2))
        edges = np.fromfile(board, "<i4", count=3 * contacts).reshape(-1, 3)
        order = np.fromfile(board, "<i4", count=2 * contacts).reshape(2, -1)
    subprocess.run(
        [
            "patch",
            "-s",
            "-o",
            str(work / "observed.cpp"),
            str(NATIVE / "propagation.cpp"),
            str(HERE / "observer.patch"),
        ],
        cwd=work,
        check=True,
    )
    executable = work / "observed"
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-ffp-contract=off",
            "-pthread",
            "-I",
            str(HERE),
            str(work / "observed.cpp"),
            "-o",
            str(executable),
        ],
        check=True,
    )
    spec = {
        "design_sha256": DESIGN,
        "board_sha256": board_hash,
        "native_source_sha256": digest((NATIVE / "propagation.cpp").read_bytes()),
        "patch_sha256": digest((HERE / "observer.patch").read_bytes()),
        "reader_sha256": digest((HERE / "observer.hpp").read_bytes()),
        "horizon": HORIZON,
        "cell_labels": room["cell_ids"],
        "path": path,
        "bridge_ports": bridge,
        "collar_ports": [12 * source + port for port in seam],
        "home": home,
        "remote": remote,
        "edges": edges[:, :2].tolist(),
        "order": order.tolist(),
        "jobs": {},
    }
    with ZipFile(output, "w") as archive:
        for direction, collar, cut, release, paired, identity in designs():
            sender, receiver = (remote, home) if direction else (home, remote)
            bank = "identity" if identity else ("paired" if paired else "fresh")
            count = 256 if identity else (128 if paired else 2048)
            seed = (
                271184529
                + 100003 * direction
                + 8191 * collar
                + 257 * cut
                + (3201301 if paired else 23 * release)
                + (740993 if identity else 0)
            )
            tag = f"{bank}-d{direction}-c{collar}-b{cut}-r{release}"
            (work / "jobs").write_text(
                f"next 5 {collar} {source} 0 {count} {HORIZON} {seed}\n"
            )
            command = [
                str(executable),
                str(work / "board.bin"),
                str(work / "jobs"),
                str(work),
                str(threads),
                "1",
                "0",
                *map(str, seam),
            ]
            if release:
                command.append(str(sender))
            env = {
                **os.environ,
                "MV_WATCH_SENDER": str(sender),
                "MV_WATCH_RECEIVER": str(receiver),
                "MV_WATCH_IDENTITY": str(int(identity)),
                "MV_WATCH_PORT": str(bridge[1] if cut else -1),
            }
            subprocess.run(command, env=env, check=True, stdout=subprocess.DEVNULL)
            original = np.fromfile(work / "next.raw", "<u2").reshape(
                count, 2 + 8 * cells
            )
            observed = np.fromfile(work / "next.watch", np.uint8).reshape(
                count, 4 + 4 * HORIZON
            )
            words = observed[:, 4:]
            times = np.column_stack(
                [
                    observed[:, :4].copy().view("<u2"),
                    original[:, 2 + 4 * cells + receiver],
                    original[:, 2 + 5 * cells + receiver],
                    original[:, 0],
                    original[:, 2 + receiver],
                ]
            ).astype("<u2")
            hashes = b"".join(hashlib.sha256(row.tobytes()).digest() for row in words)
            add(archive, tag + "/times", times.tobytes())
            add(archive, tag + "/local-hashes", hashes)
            add(
                archive, tag + "/local-words", words[: count if paired else 8].tobytes()
            )
            add(archive, tag + "/public", (work / "next.signs").read_bytes())
            spec["jobs"][tag] = dict(
                bank=bank,
                direction=direction,
                collar=collar,
                cut=cut,
                release=release,
                seed=seed,
                count=count,
            )
        add(
            archive,
            "protocol.json",
            (json.dumps(spec, sort_keys=True, separators=(",", ":")) + "\n").encode(),
        )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        generated = work / "records.zip"
        observe(work, generated, args.threads)
        target = HERE / "records.zip"
        if args.write:
            shutil.copyfile(generated, target)
        elif digest(generated.read_bytes()) != digest(target.read_bytes()):
            raise ValueError("Native acquisition differs from the archived words.")
        print(target.name, digest(generated.read_bytes()))


if __name__ == "__main__":
    main()
