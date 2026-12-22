"""Extract selected observer records from a stored LSS 202 run."""

import argparse
import json
import zipfile

from . import RecordArchive, open_source


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", help="Stored NPZ path or private s3://bucket/key")
    parser.add_argument(
        "--owner",
        type=int,
        action="append",
        default=[],
        help="Full decimal address, repeatable",
    )
    parser.add_argument(
        "--sweep",
        type=int,
        action="append",
        default=[],
        help="One-based sweep index, repeatable",
    )
    args = parser.parse_args()
    try:
        with open_source(args.archive) as stream:
            result = RecordArchive(stream).query(args.owner, args.sweep)
        print(json.dumps(result, indent=2))
    except (KeyError, OSError, ValueError, zipfile.BadZipFile) as exc:
        parser.exit(1, f"Record query refused. {exc}\n")


if __name__ == "__main__":
    main()
