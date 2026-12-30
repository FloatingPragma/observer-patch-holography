"""Construct held single-payer readings at two previously untested addresses."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
LAB = A["LAB"]
DIST = run_path(str(LAB["SOURCE"] / "read.py"))["distances"]


def challenge(level):
    chart, sites, _, preps = A["specimens"](level)
    a, _, d = sites[:3]
    ds = DIST(chart, [d])
    buyers = (
        min(h for h in chart if ds[h] == 3 and h not in sites),
        max(h for h in chart if ds[h] == 5 and h not in sites),
    )
    challenges = []
    for source in ("blank", f"{a}/1"):
        base = preps[source][2]
        before = A["directions"](base, chart)
        for p, n in zip(buyers, (17, 41), strict=True):
            bank = A["release"](base, p, n)
            challenges.append(
                dict(
                    before=before,
                    after=A["directions"](bank, chart),
                    bids=[A["bid"](base, d), A["bid"](bank, d)],
                    pages=A["fresh"](base, bank, sites),
                    answer=[p, n],
                )
            )
    return challenges


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    LAB["archive"](
        HERE / "sealed.json.gz", {n: challenge(n) for n in (1, 2)}, bool(sys.argv[1:])
    )
