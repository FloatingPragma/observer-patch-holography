"""Further conditional measurements from full Shuttle settlements."""

from pathlib import Path
import sys
from .. import run
from ..relay.run import settings

TAGS = dict(a=9721, b=9722, sham=9723)
if __name__ == "__main__":
    run.run(
        Path(sys.argv[1]),
        Path(sys.argv[2]),
        [],
        interventions=settings(),
        fresh_meters=TAGS,
    )
