"""Acquire uncued material transmissions on every real three-way junction at level twelve."""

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

DESIGN = "367c4bf3256615c9a731e348f827d451fe0d6208f6fdbbe78297251ff295afa4"


def reader():
    source = (HERE / "transit.cpp").read_text()
    for old, new in (
        ('"../../native_signal/propagation.cpp"', '"propagation.cpp"'),
        ("constexpr int stations = 5;", "constexpr int stations = 2;"),
        ("if (intervention != 1)", "if (intervention == 1)"),
        ("const int kind = boundary ? 11 : edge.kind;", "const int kind = edge.kind;"),
    ):
        if source.count(old) != 1:
            raise ValueError("Underlying acquisition changed")
        source = source.replace(old, new)
    return source


def run(out, threads):
    if hashlib.sha256((HERE / "JUNCTIONS.md").read_bytes()).hexdigest() != DESIGN:
        raise ValueError("Natural junction protocol changed")
    with (
        tempfile.TemporaryDirectory() as name,
        ZipFile(HERE / "junctions.zip") as g,
        ZipFile(out, "w") as raw,
    ):
        t = Path(name)
        geometry = json.loads(g.read("survey.json"))
        cpp = t / "sampler.cpp"
        cpp.write_text(reader())
        exe = t / "native"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-pthread",
                "-std=c++17",
                "-ffp-contract=off",
                "-I",
                str(HERE.parents[1] / "native_signal"),
                str(cpp),
                "-o",
                str(exe),
            ],
            check=True,
        )
        total = 0
        for ch, room in enumerate(geometry["rooms"]):
            board = t / "board"
            board.write_bytes(g.read(f"board{ch}.bin"))
            hub = room["junction"]
            for direction, e in enumerate(room["spokes"]):
                watch = [room["spokes"][(direction + j) % 3] for j in (1, 2)]
                gate = next(
                    (a, b)
                    for a, b in room["local_edges"]
                    if {a // 12, b // 12} == {e, hub}
                )
                plan = t / "layout"
                plan.write_bytes(
                    struct.pack(
                        "<7i24d",
                        e,
                        hub,
                        hub,
                        *watch,
                        *gate,
                        *(x for line in geometry["hand_lines"] for x in line),
                    )
                )
                jobs = []
                for control in (0, 1):
                    for s in (1, 2) if control else range(6):
                        for r in (0, 1):
                            n = 1024 if control else (4096 if s < 4 else 2048)
                            seed = (
                                66894013
                                + 1000003 * ch
                                + 100003 * control
                                + 10007 * direction
                                + 1009 * s
                                + 103 * r
                            )
                            label = f"{ch}-{control}-{direction}-{s}-{r}"
                            jobs.append((control, 0, s, r, n, seed, label))
                subprocess.run(
                    [str(exe), str(board), str(plan), name, str(threads)],
                    input="".join(" ".join(map(str, j)) + "\n" for j in jobs),
                    text=True,
                    check=True,
                )
                for _, _, _, _, n, _, label in jobs:
                    counts = (t / label).read_bytes()
                    if len(counts) != 17 * n:
                        raise ValueError("natural chamber enrollment")
                    kept = bytearray(7 * n)
                    for i, offset in enumerate((0, 1, 2, 6, 7, 12, 13)):
                        kept[i::7] = counts[offset::17]
                    put(raw, label, kept)
                    total += n
        put(
            raw,
            "source.json",
            (
                json.dumps(
                    {
                        "histories": total,
                        "design_sha256": DESIGN,
                        "generated_reader_sha256": hashlib.sha256(
                            cpp.read_bytes()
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
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / "junction-records.zip"
        run(f, a.threads)
        dest = HERE / f.name
        if a.write:
            dest.write_bytes(f.read_bytes())
        elif f.read_bytes() != dest.read_bytes():
            raise ValueError("Changed natural splitter records")
        print(
            "All native directions and controls",
            hashlib.sha256(f.read_bytes()).hexdigest(),
        )
