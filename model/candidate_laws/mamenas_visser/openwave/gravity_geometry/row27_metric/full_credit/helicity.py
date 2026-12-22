"""Acquire a helicity-labelled launch on the same intervening-source radar chamber."""

import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from acquire import NATIVE, inputs, quiet_board
from radar import exact_interval, save_or_check

HERE = Path(__file__).resolve().parent


def digest(binary):
    return hashlib.sha256(binary).hexdigest()


def acquire(threads):
    room, seam, home, collar, away = inputs()
    ports = room["local_edges"]
    complex_collar = {12 * collar + j for j in seam}
    for sender in (home, away):
        # Within one cell all possible peers are other ports of that cell. The external
        # contacts below are the only contacts capable of rotating across cells.
        assert sender != collar
        assert all(
            not ({12 * sender, n} == set(e)) for n in complex_collar for e in ports
        )
        # Omitted antipodal contacts have zero generator. Even their co-posted signs
        # are insensitive to the tag if their other stock is real. The collar is six
        # full-board links away, hence cannot share an omitted direct contact either.
        assert room["geometry"][sender][collar] == 6
    result = {}
    with tempfile.TemporaryDirectory() as temporary:
        work = Path(temporary)
        board = quiet_board(work, room, seam)
        subprocess.run(
            [
                "patch",
                "-s",
                "-o",
                str(work / "tagged.cpp"),
                str(NATIVE / "propagation.cpp"),
                str(HERE / "helicity.patch"),
            ],
            cwd=work,
            check=True,
        )
        exe = work / "tagged"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-ffp-contract=off",
                "-pthread",
                str(work / "tagged.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        contacts = int(np.fromfile(work / "board.bin", dtype="<i4", count=2)[1])
        cal = subprocess.check_output(
            [str(exe), str(work / "board.bin"), "-", "-", "1"],
            env={**os.environ, "MV_CALIBRATE_HELICITY": "1"},
            text=True,
        ).splitlines()
        measured = [line.split() for line in cal]
        control = []
        for i, (helicity, probability, hits) in enumerate(measured):
            p = float(probability)
            n = int(hits)
            assert int(helicity) == i and abs(p - i / 2) < 1e-12
            control.append(
                dict(
                    helicity=i,
                    negative_hits=n,
                    trials=8192,
                    exact_probability=i / 2,
                    measured_interval=exact_interval(n, 8192, 0.01 / 2),
                )
            )
        for d, (sender, receiver) in enumerate(((home, away), (away, home))):
            for code in (8, 9):
                base = 196613 + 1847 * d + 613 * code
                out = {}
                for paired, n in ((True, 64), (False, 512)):
                    readings = []
                    tapes = []
                    bank = []
                    for h in (0, 1):
                        seed = base if paired else base + 65537 + 8191 * h
                        (work / "job").write_text(
                            f"trial 5 {code} {collar} 0 {n} 96 {seed}\n"
                        )
                        env = {**os.environ, "MV_RAY_HELICITY": str(h)}
                        if paired:
                            env["MV_LOG_SERVICE"] = "1"
                        subprocess.run(
                            [
                                str(exe),
                                str(work / "board.bin"),
                                str(work / "job"),
                                str(work),
                                str(threads),
                                "1",
                                "0",
                                *map(str, seam),
                                str(sender),
                            ],
                            env=env,
                            check=True,
                            stdout=subprocess.DEVNULL,
                        )
                        nc = len(room["cell_ids"])
                        raw = np.fromfile(work / "trial.raw", dtype="<u2").reshape(
                            n, 2 + 8 * nc
                        )
                        times = raw[:, [2 + receiver, 2 + 4 * nc + receiver]]
                        readings.append(raw.copy())
                        if paired:
                            with (work / "trial.bits").open("rb") as stream:
                                tapes.append(stream.read())
                        else:
                            counts = np.sum(times <= 48, axis=0)
                            bank.append(
                                dict(
                                    helicity=h,
                                    hits=counts.tolist(),
                                    trials=n,
                                    intervals=[
                                        exact_interval(int(z), n, 0.01 / 16)
                                        for z in counts
                                    ],
                                    times_sha256=digest(times.tobytes()),
                                    time_histograms=[
                                        np.bincount(
                                            times[:, col], minlength=98
                                        ).tolist()
                                        for col in (0, 1)
                                    ],
                                )
                            )
                    if paired:
                        assert tapes[0] == tapes[1]
                        np.testing.assert_array_equal(readings[0], readings[1])
                        width = (96 * contacts + 7) // 8
                        assert len(tapes[0]) == n * width
                        out["paired"] = dict(
                            histories=n,
                            public_marks_compared=n * 96 * contacts,
                            per_trial_digests=[
                                digest(tapes[0][i * width : (i + 1) * width])
                                for i in range(n)
                            ],
                            joint_raw_receiver_sha256=digest(readings[0].tobytes()),
                            every_mark_and_record_equal=True,
                        )
                    else:
                        out["independent"] = bank
                result[f"direction{d}_source{code}"] = out
    return dict(
        design_sha256=digest((HERE / "HELICITY_PROTOCOL.md").read_bytes()),
        patch_sha256=digest((HERE / "helicity.patch").read_bytes()),
        native_source_sha256=digest((NATIVE / "propagation.cpp").read_bytes()),
        board_sha256=board,
        station_ids=[room["cell_ids"][v] for v in (home, collar, away)],
        chamber_cells=room["cell_ids"],
        chamber_live_links=[
            [room["cell_ids"][i // 12] for i in edge] for edge in room["local_edges"]
        ],
        contacts_per_sweep=contacts,
        paired_histories_compared=256,
        independent_histories=4096,
        isolated_contact=control,
        results=result,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = acquire(args.threads)
    save_or_check(HERE / "helicity.json", result, args.write)
    print(
        "Matched public signs:",
        sum(j["paired"]["public_marks_compared"] for j in result["results"].values()),
    )
    print(
        "Non-real neighboring reference:",
        [(x["negative_hits"], x["trials"]) for x in result["isolated_contact"]],
    )
