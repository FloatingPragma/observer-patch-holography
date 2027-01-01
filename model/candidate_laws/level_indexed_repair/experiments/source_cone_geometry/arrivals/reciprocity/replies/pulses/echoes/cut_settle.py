"""Verify the original books before keeping the two internal payment trees."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "branch_settle.py"))
R = run_path(str(HERE / "branches.py"))


def extract():
    readers = sorted({*B["LEFT"], *B["RIGHT"], 514, 516, 527})
    for original, row in zip(R["rows"](), B["capture"](readers), strict=True):
        for key in ("straight", "reverse", "digest"):
            assert original[key] == row[key]
        for key in ("words", "contacts"):
            for name, value in original[key].items():
                assert row[key].pop(int(name)) == value
        assert row["words"].keys() == row["contacts"].keys()
        assert len(row["words"]) == len(readers)-3
        yield row


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    B["A"]["save"](HERE / "interior.json.gz", list(extract()), bool(sys.argv[1:]))
