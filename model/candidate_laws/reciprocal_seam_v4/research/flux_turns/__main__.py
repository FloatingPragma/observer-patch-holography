"""Replay the comparisons and print their calibrated readings and controls."""

import json

from . import confinement, distance, floor, junction, occupation, prediction, work
from ..charged_words.words import group


def replay():
    s = junction.source()
    return dict(junction=junction.replay(s.ports), words=s.words,
                arrivals={n: junction.propagate(12, n, s.ports).tolist()
                          for n in ("parallel", "orthogonal", "even")},
                idle={n: junction.propagate(12, n, (group().unit,)*3).tolist()
                      for n in ("parallel", "orthogonal")},
                census=occupation.census(), trees=occupation.trees(8),
                forecast=prediction.run(), prices=work.sample(),
                separation=distance.survey(), bound_128=float(distance.bound(128)),
                confinement=confinement.sample(), floor=floor.sample(),
                wait={n: floor.wait(n) for n in (1, 4, 16, 32)})


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
