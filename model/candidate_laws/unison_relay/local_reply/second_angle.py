"""A second adjacent wall visit, with the same detector and end write."""

from pathlib import Path
import sys
from unittest.mock import patch

from ...unison_reply import packet
from . import clock_runs as first

HERE = first.HERE
BOOK, DATA = HERE / "side_receipts.json", HERE / "side.npz"
GROUPS = (("side", 0), ("side", 2))
standard_path = first.journey


def cases():
    for group in GROUPS:
        yield from first.series(*group)


def journey(route, k):
    if route != "side":
        raise ValueError("wrong setting")
    if k in (2, 3):
        return (1, 5) if k == 2 else (5, 1)
    return standard_path("wait", k)


class Opening(first.Opening):
    def normal(self, *, size):
        x = super().normal(size=size)
        if size == 30 and self.turn in (1, 2):
            x[5] = -12.0 if self.turn == 1 else 12.0
        return x


def pins():
    return dict(
        previous=first.pins(),
        receipt=packet.digest(first.BOOK),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "SECOND_ANGLE_PLAN.md"),
    )


def generate(repo):
    tag = pins()
    rows, arrays = {}, {}
    with (
        packet.collider(repo) as folder,
        patch.multiple(first, journey=journey, Opening=Opening),
    ):
        for g in GROUPS:
            for name, row, arm in first.batch((folder, g)):
                rows[name] = row
                arrays.update({name + "_" + k: v for k, v in arm.items()})
    if tag != pins():
        raise ValueError("inputs changed")
    packet.save(BOOK, DATA, dict(**tag, cases=rows), arrays)
    print(len(rows), sum(r["writes"] for r in rows.values()), "writes")


def load():
    yield from first.runs.deliveries(BOOK, DATA, pins(), cases())


def brackets():
    with patch.multiple(first, journey=journey, BOOK=BOOK, cases=cases, load=load):
        return first.brackets()


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
