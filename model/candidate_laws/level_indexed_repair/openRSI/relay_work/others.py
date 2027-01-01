"""Change the opening, with the same two jobs and the same sponsor reading."""

from itertools import product
from pathlib import Path
from runpy import run_path


def others(panel):
    menu = {
        (pr, pair, hand, first)
        for pr, pair, first in product((False, True), panel["PAIRS"], (40, 19))
        for hand in panel["openings"](pair)
    }
    selected = set(panel["singles"]())
    assert selected <= menu and len(menu) == 648 and len(selected) == 20
    return sorted(menu - selected)


if __name__ == "__main__":
    source = run_path(str(Path(__file__).resolve().with_name("source.py")))
    source["collect"]((46, 47, 48), "others.json.gz", others(source["D"]))
