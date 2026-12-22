"""Let the first strict contact choose which of two bits to ask for."""

from functools import partial
from pathlib import Path

from . import flight

ARCHIVE = Path(__file__).with_suffix(".json.gz")
SEED = 202612220047
N = 3072
WORDS = tuple(
    tuple(4 if c == "a" else 6 for c in name)
    for name in ("aabaabb", "bababaa", "baaaabb", "bbaaaab")
)

one = partial(flight.one, seed=SEED, itineraries=WORDS, source=0, receiver=1)


if __name__ == "__main__":
    flight.regenerate(ARCHIVE, one, N)
