"""Paired full executions with a common hand stream within each group."""

from functools import partial
from pathlib import Path
import sys

from . import reach, phase_run, run

if __name__ == "__main__":
    folder = Path(sys.argv[2])
    run.s.repeat.generate(
        Path(sys.argv[1]),
        folder,
        reach.BOOK,
        reach.pin(),
        task=partial(phase_run.one, stream=188),
    )
    run.old.packet.pack(folder, Path(sys.argv[3]), reach.BOOK)
