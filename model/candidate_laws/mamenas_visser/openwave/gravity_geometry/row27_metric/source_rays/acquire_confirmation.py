"""High-power held comparison of two physical illuminations on the same natural junction."""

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
from acquire_junctions import reader  # noqa: E402

DESIGN = "eb25f5deaf9ec536abd6fb646985c8949b9a2950e43ac6440dc24651e445c9ec"


def run(out, threads):
    if hashlib.sha256((HERE / "CONFIRM.md").read_bytes()).hexdigest() != DESIGN:
        raise ValueError("Confirmatory protocol changed")
    with (
        tempfile.TemporaryDirectory() as folder,
        ZipFile(HERE / "junctions.zip") as boards,
        ZipFile(out, "w") as ledger,
    ):
        t = Path(folder)
        g = json.loads(boards.read("survey.json"))
        room = g["rooms"][1]
        hub = room["junction"]
        board = t / "board"
        board.write_bytes(boards.read("board1.bin"))
        e = room["spokes"][2]
        a, b = room["spokes"][:2]
        gate = next(
            (a, b) for a, b in room["local_edges"] if {a // 12, b // 12} == {e, hub}
        )
        plan = t / "layout"
        plan.write_bytes(
            struct.pack(
                "<7i24d",
                e,
                hub,
                hub,
                a,
                b,
                *gate,
                *(x for line in g["hand_lines"] for x in line),
            )
        )
        source = reader()
        original = "touched[emitter] = sector[emitter] = release;"
        if (
            source.count(original) != 1
            or source.count("constexpr int horizon = 32;") != 1
        ):
            raise ValueError("Parent detector changed")
        source = source.replace(
            "constexpr int horizon = 32;", "constexpr int horizon = 8;"
        ).replace(
            original,
            "touched[emitter] = release;\n  if (placement == 0) sector[emitter] = release;\n  else if (release) material[emitter] = model.eigen[0];",
        )
        cpp = t / "confirmation.cpp"
        cpp.write_text(source)
        exe = t / "confirmation"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++17",
                "-pthread",
                "-ffp-contract=off",
                "-I",
                str(HERE.parents[1] / "native_signal"),
                str(cpp),
                "-o",
                str(exe),
            ],
            check=True,
        )
        jobs = []
        for pulse in range(2):
            for src in range(6):
                for release in range(2):
                    n = 32768 if src < 4 else 131072
                    seed = 19472639 + 1000003 * pulse + 10007 * src + 103 * release
                    name = f"{pulse}-{src}-{release}"
                    jobs.append((0, pulse, src, release, n, seed, name))
        subprocess.run(
            [str(exe), str(board), str(plan), folder, str(threads)],
            input="".join(" ".join(map(str, x)) + "\n" for x in jobs),
            text=True,
            check=True,
        )
        for _, _, _, _, n, _, name in jobs:
            data = (t / name).read_bytes()
            if len(data) != 17 * n:
                raise ValueError("Acquisition lost a receiver trial")
            kept = bytearray(7 * n)
            for i, k in enumerate((0, 1, 2, 6, 7, 12, 13)):
                kept[i::7] = data[k::17]
            put(ledger, name, kept)
        put(
            ledger,
            "source.json",
            (
                json.dumps(
                    {
                        "histories": sum(x[4] for x in jobs),
                        "design_sha256": DESIGN,
                        "reader_sha256": hashlib.sha256(cpp.read_bytes()).hexdigest(),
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
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / "confirmation.zip"
        run(f, a.threads)
        dest = HERE / f.name
        if a.write:
            dest.write_bytes(f.read_bytes())
        elif f.read_bytes() != dest.read_bytes():
            raise ValueError("Native confirmatory records differ")
        print(
            "Confirmed two physical propagating sources",
            hashlib.sha256(f.read_bytes()).hexdigest(),
        )
