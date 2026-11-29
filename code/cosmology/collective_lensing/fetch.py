"""Verify the ACT arrays against the hash-identified NASA primary archive."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import tarfile
from urllib.request import urlopen

from .measure import HERE


def digest(path):
    value = sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(4 * 1024 * 1024):
            value.update(chunk)
    return value.hexdigest()


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path)
    cli.add_argument(
        "--download",
        action="store_true",
        help="download the full public archive to --archive",
    )
    args = cli.parse_args()
    p = json.loads((HERE / "provenance.json").read_text())
    if args.download:
        if args.archive is None:
            cli.error("--download requires an explicit --archive path")
        if args.archive.exists():
            raise FileExistsError(args.archive)
        with (
            urlopen(p["archive_url"], timeout=180) as response,
            args.archive.open("wb") as output,
        ):
            while block := response.read(4 * 1024 * 1024):
                output.write(block)
    if args.archive is not None:
        assert args.archive.stat().st_size == p["archive_bytes"]
        assert digest(args.archive) == p["archive_sha256"]
        with tarfile.open(args.archive, "r:gz") as archive:
            for name, row in p["members"].items():
                member = archive.getmember(name)
                assert member.isfile()
                blob = archive.extractfile(member).read()
                assert (
                    len(blob) == row["bytes"]
                    and sha256(blob).hexdigest() == row["sha256"]
                )
                assert blob == (HERE / "data" / row["file"]).read_bytes()
    for row in p["members"].values():
        assert digest(HERE / "data" / row["file"]) == row["sha256"]
    assert digest(HERE / "data/act_dr6_lenslike.py") == p["likelihood_source_sha256"]
    assert digest(HERE / "data/ACT_LICENSE") == p["license_sha256"]
    print(
        "Verified five ACT primary data members and the pinned likelihood reader/license."
    )


if __name__ == "__main__":
    main()
