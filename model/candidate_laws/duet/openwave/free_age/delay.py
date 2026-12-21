"""A guided delay at 4 on the same two orientations. Every refusal retained."""

from functools import partial
from pathlib import Path

from . import release

PATH = Path(__file__).with_suffix(".json.gz")
SEED = 202612220103
N = 2048
one = partial(release.one, seed=SEED, guided=True)

if __name__ == "__main__":
    release.check(PATH, one, N)
