"""Reverse the 944 comparison on the other seam."""

from pathlib import Path
import sys
from .corner_run import BASE, HERE, meta, mirror, s

KEY = BASE + "-reverse"
ARMS = {KEY: (1663001, [[3, 944, 900]])}


def plan():
    return dict(**meta(), reverse=s.digest(HERE / "REVERSE_PLAN.md"))


if __name__ == "__main__":
    s.repeat.generate(
        Path(sys.argv[1]), Path(sys.argv[2]), ARMS, plan(), task=mirror.one
    )
