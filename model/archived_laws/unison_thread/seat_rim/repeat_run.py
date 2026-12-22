"""An independent timing sample. No paired draws or forced final winner."""

from itertools import product
from functools import partial
from pathlib import Path
import sys

from . import run as r

VIEW = r.HERE / "repeat_view"
RECEIVERS = [0, 319, 294, 258, 295]
BOOK = {
    f"{i:03}": v
    for i, v in enumerate(product(range(2), range(2), range(2), (-1, 1), range(32)))
}


def pin():
    return dict(**r.pin(), repeat=r.s.digest(r.HERE / "REPEAT_PLAN.md"))


if __name__ == "__main__":
    folder = Path(sys.argv[2])
    r.s.repeat.generate(
        Path(sys.argv[1]), folder, BOOK, pin(), task=partial(r.one, stream_id=183)
    )
    r.old.packet.pack(folder, Path(sys.argv[3]), BOOK)
