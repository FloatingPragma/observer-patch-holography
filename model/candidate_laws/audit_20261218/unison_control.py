"""Repeat the frozen Unison online experiment on a fixed seed, including short runs."""
import argparse
import json
from pathlib import Path
from unittest.mock import patch

from model.candidate_laws.unison import issued, reader


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="a new directory for the complete records")
    parser.add_argument("--seed", type=int, choices=(4804, 0x1A517A42), default=0x1A517A42)
    args = parser.parse_args()
    args.folder.mkdir(parents=True, exist_ok=False)
    with patch.object(reader, "ROOT", args.folder):
        result = issued.acquire(str(args.seed), args.seed)
    report = dict(level=3, homes=1280, seed=args.seed, **result)
    text = json.dumps(report, indent=2, allow_nan=False) + "\n"
    (args.folder / str(args.seed) / "result.json").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
