"""Pack only the sources and the parent receipt used by this private worker."""

import gzip
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import sys
import tarfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
V4 = HERE.parents[1]
BASE = V4.parent / "reciprocal_seam"


def pack(destination):
    files = [
        HERE / name
        for name in (
            "census.py",
            "fast.py",
            "fast.cpp",
            "follow.py",
            "follow.json",
            "follow_arrival.py",
            "worker.py",
        )
    ]
    files.extend(
        [
            V4 / "__init__.py",
            V4 / "dynamics.py",
            BASE / "runs/read_selected.py",
            BASE / "cloud/electric_storage.py",
            BASE / "electric_archive.py",
            BASE / "level202_observer.py",
        ]
    )
    inputs = {"rer/" + p.relative_to(ROOT).as_posix(): p for p in files}
    inputs["input/level202-central.json"] = (
        BASE / "runs/level202-r7904/level202-central.json"
    )
    with (
        destination.open("wb") as out,
        gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0) as stream,
        tarfile.open(fileobj=stream, mode="w|") as archive,
    ):
        for name, p in sorted(inputs.items()):
            data = p.read_bytes()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            archive.addfile(info, BytesIO(data))
    return sha256(destination.read_bytes()).hexdigest()


if __name__ == "__main__":
    print(pack(Path(sys.argv[1])))
