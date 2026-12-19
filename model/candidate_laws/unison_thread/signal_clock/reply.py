"""Test the return on 174 and repeat with fresh detectors, including the blank."""

import sys
from pathlib import Path

from . import fresh
from .run import BASE, HERE, pin, s, mirror

REPLY = [174, 0, 256]
ARMS = {
    BASE + "-reply": (1663001, [REPLY]),
    BASE + "-blank": (1663001, [[110, 1279, 1276], REPLY]),
}


def plan():
    return dict(**pin(), reply=s.digest(HERE / "RETURN_PLAN.md"))


if __name__ == "__main__":
    repo, root, *extra = map(Path, sys.argv[1:])
    if not extra:
        s.repeat.generate(repo, root, ARMS, plan(), task=mirror.one)
    else:
        baseline, test = extra
        if pin()["baseline"] != s.digest(baseline / "manifest.json"):
            raise ValueError("different opening")
        settings = {
            f"reply-{i}": ("reply", i, root if i else baseline) for i in range(2)
        }
        s.repeat.generate(
            repo,
            test,
            settings,
            dict(**plan(), arms=s.digest(root / "manifest.json")),
            task=fresh.one,
        )
