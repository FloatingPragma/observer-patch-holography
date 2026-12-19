"""The fourth local launch, selected on the prior three conditional fronts."""

from pathlib import Path
import sys

from .run import HERE, BASE, mirror, s, pin

KEY = BASE + "-corner"
ARMS = {KEY: (1663001, [[2, 944, 947]])}


def meta():
    return dict(
        **pin(),
        corner=s.digest(HERE / "CORNER_PLAN.md"),
        early=s.digest(HERE / "nonzero.json"),
    )


if __name__ == "__main__":
    s.repeat.generate(
        Path(sys.argv[1]), Path(sys.argv[2]), ARMS, meta(), task=mirror.one
    )
