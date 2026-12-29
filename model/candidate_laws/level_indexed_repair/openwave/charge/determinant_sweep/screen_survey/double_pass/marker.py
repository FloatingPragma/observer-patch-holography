"""Mark the idle co-located resident separately; compare every paid direction."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "based.py"))


def campaign(level):
    with gzip.open(HERE / f"level{level}.json.gz", "rt") as handle:
        previous = json.load(handle)
    base = PRIOR["prepare"](level, stock=1)
    survey = PRIOR["Survey"](level, previous["drain"])
    arms = []
    for (added, contour), prior in zip(
            ((v, p) for v, p in survey.based() if p), previous["arms"], strict=True):
        rows = {}
        for sense, path in ((1, contour), (-1, [0, *contour[:0:-1]])):
            for lane in (0, 1):
                key = f"{sense}/{lane}"
                marks = (4, 2) if lane else (1, 4)
                bank = PRIOR["run_dual"](base, path, marks, launch=(1-lane, lane))
                old = prior[key+"/free"]
                written = np.flatnonzero(bank.credit+bank.debit)
                assert {str(u) for u in written} == old.keys()
                for u in written:
                    assert (bank.words(int(u)) & 223).tobytes().hex() == old[str(u)]
                rows[key] = [bank.words(i).tobytes().hex() for i in (0, 1)]
        arms.append(rows)
    return arms


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    for level in (1, 2):
        data = json.dumps(campaign(level), sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"marker{level}.json.gz"
        if sys.argv[1:] and not path.exists():
            path.write_bytes(gzip.compress(data, mtime=0))
        assert gzip.decompress(path.read_bytes()) == data
        print("Rechecked all marked and unmarked directions at level", level, flush=True)
