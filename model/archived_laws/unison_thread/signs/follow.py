"""A prospective replay on the second history selected by the original closing readings."""

from pathlib import Path
import sys
import json
from . import select, rerun
from ..caps import repeat


def choice():
    return json.loads((select.HERE / "priority.json").read_bytes())["choice"]


def pin():
    return dict(**rerun.pin(), forecast=select.digest(select.HERE / "priority.json"))


if __name__ == "__main__":
    s = choice()
    level, seed = s["key"].split("-")
    repeat.generate(
        Path(sys.argv[1]),
        Path(sys.argv[2]),
        {"even": (int(level[1:]), int(seed), s["even"])},
        pin(),
        task=rerun.one,
    )
