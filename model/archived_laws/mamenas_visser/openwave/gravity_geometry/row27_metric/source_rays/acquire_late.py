"""Acquire continuing native local words both through and away from the active source."""

import argparse
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire import put  # noqa: E402

DESIGN = "987505ad91cc7250980ddee2b9d527de0118ad7e43e27663daaa57be9ca0ed6b"


def acquire(path, threads):
    if hashlib.sha256((HERE / "AFTER_ARRIVAL.md").read_bytes()).hexdigest() != DESIGN:
        raise ValueError("Late detector design changed")
    with (
        tempfile.TemporaryDirectory() as temp,
        ZipFile(HERE / "geometry.zip") as source,
        ZipFile(path, "w") as dest,
    ):
        work = Path(temp)
        geo = json.loads(source.read("geometry.json"))
        exe = work / "late"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-pthread",
                "-ffp-contract=off",
                "-std=c++17",
                str(HERE / "late.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        total = 0
        for ch, r in enumerate(geo["rooms"]):
            board = work / "board"
            board.write_bytes(source.read(f"board{ch}.bin"))
            layout = work / "layout"
            layout.write_bytes(
                struct.pack(
                    "<10i",
                    r["launcher"],
                    *r["collars"],
                    *r["receivers"],
                    *r["transverse_ports"],
                )
            )
            jobs = []
            for arm in range(3):
                for side in range(2):
                    for bank in range(2):
                        for rel in range(2):
                            n = (8192 if arm == 0 else 1024) * (1 + bank)
                            seed = (
                                41882449
                                + 1000003 * ch
                                + 100003 * arm
                                + 10007 * side
                                + 1009 * bank
                                + 103 * rel
                            )
                            key = f"{ch}-{arm}-{side}-{bank}-{rel}"
                            jobs.append((arm, side, rel, n, seed, key))
            subprocess.run(
                [str(exe), str(board), str(layout), temp, str(threads)],
                input="".join(" ".join(map(str, row)) + "\n" for row in jobs),
                text=True,
                check=True,
            )
            for _, _, _, n, _, key in jobs:
                data = (work / key).read_bytes()
                if len(data) != n * 32:
                    raise ValueError("late trial enrollment")
                put(dest, key, data)
                total += n
        put(
            dest,
            "source.json",
            (
                json.dumps(
                    {
                        "design_sha256": DESIGN,
                        "histories": total,
                        "native_reader_sha256": hashlib.sha256(
                            (HERE / "late.cpp").read_bytes()
                        ).hexdigest(),
                    }
                )
                + "\n"
            ).encode(),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--threads", type=int, default=4)
    a = p.parse_args()
    with tempfile.TemporaryDirectory() as scratch:
        f = Path(scratch) / "late-records.zip"
        acquire(f, a.threads)
        dest = HERE / f.name
        if a.write:
            dest.write_bytes(f.read_bytes())
        elif f.read_bytes() != dest.read_bytes():
            raise ValueError("changed native histories")
        print(
            "Native continuing detector records",
            hashlib.sha256(f.read_bytes()).hexdigest(),
        )
