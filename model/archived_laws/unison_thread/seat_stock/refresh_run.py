"""Fresh competing offers on the eight homes, then fresh noise throughout."""

from functools import partial
from pathlib import Path
import sys

from . import eight_run as r

BOOK = {f"{i:03}": i for i in range(256)}
VIEW = r.HERE / "refresh_view"


def pin():
    return dict(**r.pin(), refresh=r.s.digest(r.HERE / "REFRESH_PLAN.md"))


if __name__ == "__main__":
    root = Path(sys.argv[2])
    r.s.repeat.generate(
        Path(sys.argv[1]), root, BOOK, pin(), task=partial(r.one, fresh=True)
    )
    r.packet.pack(root, Path(sys.argv[3]), BOOK)
