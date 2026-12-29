"""Reverse the echo roles on a continuing bank after a funded eight-receipt turnaround."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
echo = run_path(str(HERE / "acquire.py"))


def sample():
    rows = {}
    for arm, mask, base, _, _, _, _, sites in echo["prefix"]["prepared_frames"]():
        by_target = {}
        for y in (4, 91, 207):
            # The delayed control uses both bursts after their answers.
            # All funding and per-door counts match the waiting experiment.
            modes = {}
            for mode in ("held", "late"):
                bank = base
                surveys = []
                for rev in (False, True):
                    path, tip, helper = echo["route"](sites, y, rev)
                    bank, words = echo["window"](
                        bank, sites, path, tip, helper, mode, wait=8
                    )
                    surveys.append(words)
                modes[mode] = surveys
            by_target[str(y)] = modes
        rows[f"{arm}/{mask}"] = by_target
    assert len(rows) == 32
    return rows


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = json.dumps(sample(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "crossed.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("Verified 96 continuing reciprocal experiments and 96 paired late controls.")
