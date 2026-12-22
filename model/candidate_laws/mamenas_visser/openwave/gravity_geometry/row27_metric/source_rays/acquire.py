"""Reacquire complete five-receiver histories from the native C++ formation kernel."""

import argparse
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import tempfile
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

HERE = Path(__file__).resolve().parent
DESIGN = "6fa436952a486dfbefec6fabbc30551fbf8ebf640f6ab11791dfa9b56f1bb31d"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def jobs(chamber):
    for change in range(3):
        sources = (range(6), (1, 2), (2,))[change]
        for side in range(2):
            for src in sources:
                for release in (1,) if change == 2 else (0, 1):
                    n = ((2048 if src < 4 else 1024), 1024, 512)[change]
                    seed = (
                        97273111
                        + 1000003 * chamber
                        + 100003 * change
                        + 10007 * side
                        + 1009 * src
                        + 103 * release
                    )
                    yield (
                        change,
                        side,
                        src,
                        release,
                        n,
                        seed,
                        f"{chamber}-{change}-{side}-{src}-{release}",
                    )


def put(a, name, data):
    z = ZipInfo(name, (1980, 1, 1, 0, 0, 0))
    z.compress_type = ZIP_DEFLATED
    a.writestr(z, data)


def run(out, threads):
    if sha(HERE / "DESIGN.md") != DESIGN:
        raise ValueError("Protocol changed")
    with (
        tempfile.TemporaryDirectory() as tmp,
        ZipFile(HERE / "geometry.zip") as geometry,
        ZipFile(out, "w") as ledger,
    ):
        t = Path(tmp)
        payload = json.loads(geometry.read("geometry.json"))
        exe = t / "transit"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++17",
                "-ffp-contract=off",
                "-pthread",
                str(HERE / "transit.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        ntrials = 0
        for chamber, room in enumerate(payload["rooms"]):
            board = t / "board.bin"
            board.write_bytes(geometry.read(f"board{chamber}.bin"))
            layout = [
                room["launcher"],
                *room["collars"],
                *room["receivers"],
                *room["transverse_ports"],
            ]
            probes = [x for line in payload["hand_lines"] for x in line]
            plan = t / "layout"
            plan.write_bytes(struct.pack("<10i24d", *layout, *probes))
            schedule = list(jobs(chamber))
            subprocess.run(
                [str(exe), str(board), str(plan), tmp, str(threads)],
                input="".join(" ".join(map(str, j)) + "\n" for j in schedule),
                text=True,
                check=True,
            )
            for _, _, _, _, n, _, name in schedule:
                rows = (t / name).read_bytes()
                if len(rows) != 17 * n:
                    raise ValueError("Lost enrolled history")
                put(ledger, name, rows)
                ntrials += n
        receipt = {
            "protocol_sha256": DESIGN,
            "geometry_sha256": sha(HERE / "geometry.zip"),
            "reader_sha256": sha(HERE / "transit.cpp"),
            "upstream_sha256": sha(HERE.parents[1] / "native_signal/propagation.cpp"),
            "histories": ntrials,
            "bytes_per_trial": 17,
        }
        put(
            ledger, "source.json", (json.dumps(receipt, sort_keys=True) + "\n").encode()
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--threads", default=4, type=int)
    a = p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / "records.zip"
        run(f, a.threads)
        dest = HERE / f.name
        if a.write:
            dest.write_bytes(f.read_bytes())
        elif f.read_bytes() != dest.read_bytes():
            raise ValueError("Native receiver records changed")
        print("Reproduced five-station histories", sha(f))
