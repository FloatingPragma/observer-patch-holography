"""Five interventions on the same unmodified random L3 history."""

from pathlib import Path
import sys
from ..one_write import large, mirror, settle as s

HERE = Path(__file__).parent
KEY = large.KEY
ORIGINAL = s.HERE
CHANGES = {
    "prior": [[53, 394, 397]],
    "stay": [[54, 397, i] for i in (394, 389, 399)],
    "one": [[54, 394, 441]],
    "wait": [[55, 441, 443]],
    "near": [[55, 443, 440]],
}
ARMS = {KEY + "-" + k: (1643001, v) for k, v in CHANGES.items()}


def pin():
    return dict(
        plan=s.digest(HERE / "PLAN.md"),
        collider=s.run.booking.KERNEL,
        kernel=s.run.KERNEL_HASH,
        reference={
            name: s.digest(ORIGINAL / name)
            for name in ("large.json", "large-mirror.json", "fork.json")
        },
    )


if __name__ == "__main__":
    s.repeat.generate(*map(Path, sys.argv[1:]), ARMS, pin(), task=mirror.one)
