"""Fresh releases for the fit to two bends and the blind prediction of a third."""

from pathlib import Path
import sys
from . import law as corner
from ..interference import law as original
from ...unison_return_field.replay import release

BOOK = ((1, 127192), (2, 127193), (2, 128193), (2, 129193))
SOURCES = {"corner": corner, "original": original}


def settings(level, seed):
    return [dict(level=level, seed=seed, arm=arm) for arm in ("native", "blind")]


def folder(root, source, seed):
    return root / f"{source}-{seed}"


if __name__ == "__main__":
    root, ld = map(Path, sys.argv[1:3])
    root.mkdir(exist_ok=True, parents=True)
    for level, seed in BOOK:
        for key, src in SOURCES.items():
            dest = folder(root, key, seed)
            print(dest.name, flush=True)
            release(dest, ld, src.LAW, settings(level, seed), src.trial)
