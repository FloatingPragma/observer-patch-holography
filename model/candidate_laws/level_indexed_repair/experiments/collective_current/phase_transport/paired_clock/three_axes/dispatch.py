"""Repeat the original descending mask 28 with U and B registered."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE / "acquire.py"))
LAB = TEST["LAB"]


# Latest foreign credit at each local receipt in the extra registration.
MARKS_U = (
    3,
    3,
    3,
    3,
    6,
    6,
    6,
    6,
    9,
    12,
    12,
    12,
    15,
    15,
    15,
    15,
    18,
    18,
    18,
    18,
    21,
    24,
    24,
    24,
    27,
    27,
    27,
    27,
)
MARKS_B = (
    0,
    0,
    0,
    0,
    2,
    4,
    4,
    4,
    7,
    7,
    9,
    9,
    9,
    12,
    12,
    12,
    14,
    16,
    16,
    16,
    19,
    19,
    21,
    21,
    21,
    24,
    24,
    24,
)


def compare():
    reader = run_path(str(HERE / "read.py"))
    old = reader["panel"]("train")[202, 1, True][28]
    new = reader["panel"]("new")[202, 1, False][28]
    assert old["paid"] == new["paid"]
    assert old["u_ops"][47:52] == (3, 2, 5, 4, 0)
    assert old["got"][8] == 26 and old["paid"][8] == (49, 24)
    assert MARKS_B[25] == 24 and MARKS_U[23:26] == (24, 27, 27)
    assert new["b_at_u"][23:26] == [24, 24, 27]
    return old["u_ops"][47:52], new["u_ops"][47:52]


def repeat():
    import sys

    sys.path.insert(0, str(HERE.parents[7]))
    sys.path.insert(0, str(HERE.parents[4]))
    from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import (
        registration,
    )

    mirror = run_path(str(LAB["LAB"]["LAB"]["legacy"] / "mirror_run.py"))
    train = gzip.decompress(LAB["TRAIN"].read_bytes())
    assert sha256(train).hexdigest() == run_path(str(HERE / "read.py"))["BASE"]["TRAIN"]
    (original,) = [row for row in json.loads(train) if row[0] == [202, 1, True, 4, 28]]
    design, books, old, wide = original
    for reverse in (False, True):
        pairs, logs = LAB["capture"](
            mirror, registration, design, reverse, (LAB["C"], (-1, 1))
        )
        assert logs == books and pairs[0][1] == old[1][1]
        assert pairs[0][0] == (wide[1] if reverse else old[1][0])
        if not reverse:
            first = pairs[1][1]
        assert pairs[1][1] == first
    assert first == [list(MARKS_U), list(MARKS_B)]
    return first


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(repeat())
    print(compare())
