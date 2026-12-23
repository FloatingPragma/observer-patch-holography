"""Hold the files of a run against a second, independent computation of the law.

    python -m model.candidate_laws.hinge.verify runs/level-05/hinge-321

The run executes the repair one corner at a time and the wave one home at a
time. This check computes both a second way, with different code: the
reversals from the count of missed votes below each corner (`law.settle`) and
the wave with array arithmetic on unbounded integers (`law.step`). It then
compares the settled signs, the reversed sides in their write order, the
counts and every stored receipt of every kept observer, integer for integer.
"""

import json
import sys
import time
from pathlib import Path

import numpy as np

from . import law
from .records import read_words
from .run import observers, targets
from .screen import Screen


def verify(folder):
    folder = Path(folder)
    clock = time.time()
    summary = json.loads((folder / "summary.json").read_text())
    screen = Screen(summary["level"])
    first = np.load(folder / "opening.npy")
    assert np.array_equal(first, law.opening(screen, summary["seed"])), "opening"
    signs, (h, k), deposits = law.settle(screen, first, targets(screen, summary["rule"]))
    assert np.array_equal(signs, np.load(folder / "signs.npy")), "settled signs"
    assert np.array_equal(np.stack([h, k], 1), np.load(folder / "reversed.npy")), "reversed sides and their order"
    assert np.array_equal(deposits, np.load(folder / "deposits.npy")), "counts"
    who = np.load(folder / "observers.npy")
    assert np.array_equal(who, observers(screen, len(who), summary["seed"])), "observers"
    words = law.start(screen, deposits).astype(object)
    for t in range(summary["rounds"] + 1):
        stored = read_words(folder, [t])[t]
        assert np.array_equal(stored, words[who]), f"receipts of round {t}"
        if t < summary["rounds"]:
            words = law.step(screen, signs, words)
    return dict(run=str(folder), homes=screen.n_homes, corners_visited=screen.n_corners, reversed_sides=int(len(h)),
                rounds_compared=summary["rounds"], identical=True, seconds=round(time.time() - clock, 1))


if __name__ == "__main__":
    for folder in sys.argv[1:]:
        print(json.dumps(verify(folder)), flush=True)
