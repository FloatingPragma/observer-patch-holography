"""Replay native board propagation and save or compare the observable station histories."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from apparatus import AGES, HERE, SRC, export, digest


def jobs():
    specs = []
    for src in SRC:
        for age in AGES:
            specs.append((f"uniform_{src}_{age}", 0, 1, src, age, 192))
    for label, env, mode in (
        ("blank", 0, 0),
        ("no_repair", 0, 3),
        ("polar", 0, 2),
        ("opposite_host", 4, 1),
    ):
        specs.append((label, env, mode, 53, 0, 128 if mode else 8))
    for name, env in (("incumbent", 1), ("archive_aligned", 2), ("archive_complex", 3)):
        for age in AGES:
            for mode in (0, 1):
                specs.append((f"{name}_{age}_{mode}", env, mode, 191, age, 64))
    for i in range(4):
        specs.append((f"cap_{i}", 5, 4 + i, 53, 0, 128))
    for mode in (8, 9):
        specs.append((f"mixture_{mode}", 5, mode, 53, 0, 384))
    return [(*rec, 64, 240391400 + 127 * i) for i, rec in enumerate(specs)]


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--threads", type=int, default=4)
    cli.add_argument("--scratch", type=Path)
    arg = cli.parse_args()
    configured = jobs()

    def run(tmp):
        dist, info = export(tmp)
        board = tmp / "board.bin"
        exe = tmp / "propagation"
        jobfile = tmp / "jobs.txt"
        jobfile.write_text("".join(" ".join(map(str, j)) + "\n" for j in configured))
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-ffp-contract=off",
                "-pthread",
                str(HERE / "propagation.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        subprocess.run(
            [str(exe), str(board), str(jobfile), str(tmp), str(arg.threads)], check=True
        )
        receipts = {"link_distance": dist}
        meta = {}
        for tag, env, mode, source, age, reps, horizon, seed in configured:
            data = np.fromfile(tmp / (tag + ".raw"), dtype="<u2").reshape(
                reps, 2 + 4 * info["size"]
            )
            receipts[tag] = data
            meta[tag] = dict(
                environment=env,
                mode=mode,
                source=source,
                start=age,
                repeats=reps,
                horizon=horizon,
                seed=seed,
                raw_sha256=hashlib.sha256(data.tobytes()).hexdigest(),
            )
        info["jobs"] = meta
        info["board_sha256"] = digest(board)
        info["designs"] = {k: digest(HERE / k) for k in ("DESIGN.md", "ACQUISITION.md")}
        path = HERE / "observer_records.npz"
        manifest = HERE / "acquisition.json"
        if arg.write:
            np.savez_compressed(path, **receipts)
            manifest.write_text(json.dumps(info, indent=2) + "\n")
        else:
            with np.load(path) as old:
                assert set(old) == set(receipts)
                for key, v in receipts.items():
                    np.testing.assert_array_equal(v, old[key])
            assert info == json.loads(manifest.read_text())
        print(
            "Verified native acquisitions, reconstructed adjacency and complete causal cut census.",
            flush=True,
        )

    if arg.scratch:
        arg.scratch.mkdir(parents=True, exist_ok=True)
        run(arg.scratch)
    else:
        with tempfile.TemporaryDirectory() as td:
            run(Path(td))


if __name__ == "__main__":
    main()
