"""Named optical clock paths and calibration settings."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SCAN = HERE.parents[1] / "particle_identification/joint/pair_line/return_scan"
ORIGINAL = run_path(str(SCAN / "speed/routes.py"))
J, X, S, T = (ORIGINAL[k] for k in ("J", "X", "SCIENCE", "RECEIVER"))
H = (
    J, 32676879, 32676872, 32670737, 32670832, 32670839, 32670834,
    32670845, 32670820, 32670731, 32670734, 32670733, 32670744, 32670723, T,
)
SIDE = (
    (S, (7, 8, 9, 11), (32674328, 32674309, 33360896, 33358336)),
    (H, (3, 6, 9, 12), (32670742, 32670741, 32670746, 32670751)),
)
DUMP = 33358340
PREFIX = [0, 1, 3, 7, 15]


def trials():
    for m in PREFIX:
        for n in PREFIX:
            for arm in ("direct", "return", "diverted", "miss", "replacement"):
                yield arm, m, n, 0
    for m in (0, 1, 2, 4, 8):
        for n in (0, 1, 2, 4, 8):
            if m in PREFIX and n in PREFIX:
                continue
            for arm in ("direct", "return"):
                yield arm, m, n, 0
    for i, (_, _, satellites) in enumerate(SIDE):
        for bit, v in enumerate(satellites):
            for arm in ("direct", "return"):
                yield arm, (1 << bit if i == 0 else 0), (1 << bit if i else 0), v
