"""Two successive native launches at each annular home on 32 cleared banks."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
ANNULUS = HERE.parent
CUT = ANNULUS.parents[1]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def acquire():
    law = run_path(str(CUT / "acquire.py"))
    inputs = load(ANNULUS / "books.json.gz")
    stations = load(ANNULUS / "pings/books.json.gz")["annulus"]
    working = [int(h) for h in load(CUT / "books-202-1500.json.gz")["sites"]]
    captures = {}
    for opening in (1500, 1502):
        parent = law["Settlement"](
            law["prepare"](202, seed=opening, stock=4, reverse_priority=True)
        ).advance()
        starting_clocks = {str(h): int(parent.credit[h]) for h in stations}
        arms = {}
        for mask in range(8):
            extra = [s for bit, s in enumerate((9, 4, 6)) if mask & (1 << bit)]
            for donor in (0, 3):
                label = f"{mask}/{donor}"
                bank = law["settle"](parent, [donor, *extra])
                assert law["paid_words"](parent, bank) == inputs[str(opening)]["arms"][label]
                assert np.all(bank.stock[working] == 1)
                runs = {}
                for home in stations:
                    first = law["settle"](bank, [home])
                    second = law["settle"](first, [home])
                    assert np.array_equal(second.stock[:-1], bank.stock[:-1])
                    assert second.stock[-1] == bank.stock[-1] + 2
                    runs[str(home)] = [law["paid_words"](bank, first),
                                       law["paid_words"](first, second)]
                arms[label] = runs
            print(f"Opening {opening}, background {mask} verified.", flush=True)
        captures[str(opening)] = dict(openingCredits=starting_clocks, arms=arms)
    return captures


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    path = HERE / "books.json.gz"
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
