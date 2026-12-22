"""The original closing meters. No paired settings or answers."""

from pathlib import Path
import sys
import numpy as np
from . import read, select
from ..compass import archive

if __name__ == "__main__":
    root = Path(sys.argv[1])
    cases = archive.cases()
    rows = {}
    for k, counts in select.report()["counts"].items():
        if counts[2]:
            _, tape = read.deliver(root / k, cases[k])
            rows[k] = tape["close"][:10].copy()
    np.savez_compressed(sys.argv[2], **rows)
