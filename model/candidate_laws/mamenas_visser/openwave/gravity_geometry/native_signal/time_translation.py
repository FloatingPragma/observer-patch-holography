"""Use paired innovations to test the same finite ruler after 65,536 quiet service sweeps."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from apparatus import HERE, SEAMS, rotations
from long_signal import export_board


def measure(folder):
    rooms = json.loads((HERE / "local_calibrations.json").read_text())["rooms"]
    # Every quiet service has identical inputs with a certain positive SWAP.
    # Its two sector projectors act as the identity on the occupied triplet.
    kinds = set(SEAMS)
    for room in rooms:
        kinds.update(tuple(np.array(pair) % 12) for pair in room["local_edges"])
    for p, q in kinds:
        np.testing.assert_allclose(
            rotations(int(p), int(q))[0, 0], np.eye(3), atol=1e-13
        )
    exe = folder / "propagation"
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
    sectors = np.zeros(81920 * 12, np.uint8)
    result = []
    for index, room in enumerate(rooms):
        sub = folder / f"room{index}"
        sub.mkdir()
        export_board(sub, room, sectors, archived=False)
        dates = (0, 65536, 9, 65545)
        rows = []
        for age in dates:
            # Couple two equal-parity reruns; every path and parity uses a fresh seed.
            seed = 24903319 + 641 * index + 17 * (age % 2)
            rows.append(f"d{age} 0 1 {room['source']} {age} 48 64 {seed}\n")
        jobfile = sub / "jobs.txt"
        jobfile.write_text("".join(rows))
        subprocess.run(
            [str(exe), str(sub / "board.bin"), str(jobfile), str(sub), "2", "1", "0"],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        for first, later in ((0, 65536), (9, 65545)):
            short = (sub / f"d{first}.raw").read_bytes()
            late = (sub / f"d{later}.raw").read_bytes()
            assert short == late
            C = len(room["cell_ids"])
            records = np.frombuffer(short, dtype="<u2").reshape(48, 2 + 8 * C)
            arrivals = records[:, 2 + room["receiver"]]
            result.append(
                dict(
                    path=index + 1,
                    dates=[first, later],
                    paired_histories=48,
                    compared_receiver_and_source_registers=records.size,
                    remote_hits_by_stop=int((arrivals <= 64).sum()),
                    record_sha256=hashlib.sha256(short).hexdigest(),
                )
            )
    return dict(quiet_contact_types=len(kinds), checks=result)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    options = cli.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        value = measure(Path(folder))
    dest = HERE / "time-translation.json"
    if options.write:
        dest.write_text(json.dumps(value, indent=2) + "\n")
    else:
        assert value == json.loads(dest.read_text())
    print(
        "All 768 coupled histories have identical source, terminal and internal records after a 65,536-sweep shift."
    )
