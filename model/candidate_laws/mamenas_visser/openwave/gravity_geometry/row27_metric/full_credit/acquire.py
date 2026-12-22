"""Acquire both directions from the unchanged native formation executable."""

import argparse
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
NATIVE = HERE.parents[1] / "native_signal"
sys.path.insert(0, str(NATIVE))
from independent_probe import inputs, quiet_board  # noqa: E402

HORIZON = 96
SIZES = (2048, 4096)
CODES = (6, 8, 9)
DESIGN_SHA = "e3fce25fb1a9adf9c8fa33fef854323d4e7adf8de4b014029149bd9503ceda6a"


def arm(bank, direction, code, launch):
    return f"b{bank}_d{direction}_c{code}_s{launch}"


def acquire(threads):
    if hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() != DESIGN_SHA:
        raise ValueError("Experimental protocol differs")
    room, seam, home, collar, away = inputs()
    records = {}
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        quiet_board(work, room, seam)
        executable = work / "propagation"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-ffp-contract=off",
                "-pthread",
                str(NATIVE / "propagation.cpp"),
                "-o",
                str(executable),
            ],
            check=True,
        )
        for direction, (sender, receiver) in enumerate(((home, away), (away, home))):
            for launch in (0, 1):
                jobs = []
                for bank, size in enumerate(SIZES):
                    for code in CODES:
                        tag = arm(bank, direction, code, launch)
                        seed = (
                            8137741
                            + 104729 * bank
                            + 7907 * direction
                            + 421 * code
                            + 97 * launch
                        )
                        jobs.append(
                            f"{tag} 5 {code} {collar} 0 {size} {HORIZON} {seed}\n"
                        )
                (work / "jobs").write_text("".join(jobs))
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
                if launch:
                    command.append(str(sender))
                subprocess.run(command, check=True)
                for bank, size in enumerate(SIZES):
                    for code in CODES:
                        tag = arm(bank, direction, code, launch)
                        cells = len(room["cell_ids"])
                        raw = np.fromfile(work / (tag + ".raw"), dtype="<u2").reshape(
                            size, 2 + 8 * cells
                        )
                        records[tag] = raw[
                            :, [2 + receiver, 2 + 4 * cells + receiver]
                        ].astype(np.uint8)
                        assert np.all(
                            (records[tag] > 0) & (records[tag] <= HORIZON + 1)
                        )
                        (work / (tag + ".raw")).unlink()
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    records = acquire(args.threads)
    path = HERE / "native-times.npz"
    if args.write:
        np.savez_compressed(path, **records)
    else:
        with np.load(path, allow_pickle=False) as prior:
            assert set(prior.files) == set(records)
            for k, values in records.items():
                np.testing.assert_array_equal(values, prior[k])
    print("Raw histories:", sum(map(len, records.values())))
