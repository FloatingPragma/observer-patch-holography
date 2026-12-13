"""Rebuild the exact source bundle for levels 8, 10 and 13 from RER."""

import gzip
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import sys
import tarfile

from .pack import BASE, HERE, ROOT


def pack(destination):
    files = [
        HERE / "sphere.cpp",
        HERE / "spheres.py",
        HERE / "spheres_reference.json",
        BASE / "cloud/electric_storage.py",
        BASE / "level202_observer.py",
    ]
    with (
        destination.open("wb") as out,
        gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0) as stream,
        tarfile.open(fileobj=stream, mode="w|") as archive,
    ):
        for path in files:
            name = (
                "reference.json"
                if path.suffix == ".json"
                else "rer/" + path.relative_to(ROOT).as_posix()
            )
            data = path.read_bytes()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            archive.addfile(info, BytesIO(data))
    return sha256(destination.read_bytes()).hexdigest()


if __name__ == "__main__":
    print(pack(Path(sys.argv[1])))
