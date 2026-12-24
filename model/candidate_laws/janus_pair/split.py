"""Break only the shared draw and measure what survives in new replies."""

from collections import Counter
from hashlib import sha256
import json

from ..janus import network
from .release import run


def arm(split):
    sha = sha256()
    tally = Counter()
    for seed in range(14185300, 14185428):
        path, shifted, negative, errors, _ = run(1, seed, (0,), sha, split=split)
        tally["moved"] += path[-1] != 0
        tally["hits"] += path[-1] in negative[-1]
        tally["shifted"] += shifted in negative[-1]
        tally["final_negative"] += len(negative[-1])
        tally["single"] += len(negative[-1]) == 1
        tally["errors"] += errors
    return dict(split=split, seed=14185300, count=128, sha256=sha.hexdigest(), **tally)


def survey():
    return dict(
        atlas=network.levels()[1][1].mesh[0]["native_sha256"],
        runs=[arm(s) for s in (0, 1, 8)],
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
