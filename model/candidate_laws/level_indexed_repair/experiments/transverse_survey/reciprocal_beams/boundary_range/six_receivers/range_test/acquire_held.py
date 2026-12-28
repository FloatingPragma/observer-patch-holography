"""Acquire direct 13-to-51 detector comparisons on two fresh bounded openings."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SIX = HERE.parent
sys.path.insert(0, str(SIX))
from acquire_modes import (  # noqa: E402
    GATES,
    RING,
    SWITCHES,
    Settlement,
    checkpoint,
    grants,
    prepare,
    settle,
    since,
    survey,
)

sys.path.insert(0, str(SIX.parent / "free_return"))
from source_records import source_archive  # noqa: E402


def acquire():
    out = {}
    for seed in (1499, 1500):
        original = source_archive(seed)
        cold = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        active = np.flatnonzero(cold.a.active)
        assert cold.settled and (cold.stock[active] == 1).all()
        assert (original["level"], original["seed"], original["sink"]) == (
            202,
            seed,
            cold.a.sink,
        )
        assert original["sourcePairs"] == [list(pair) for pair in SWITCHES]
        assert {str(h) for h in active} == original["sites"].keys()
        for h in active:
            actual = dict(
                near=cold.near[h].tolist(),
                priority=cold.priority[h].tolist(),
                hand=int(cold.hand[h]),
                credit=int(cold.credit[h]),
                debit=int(cold.debit[h]),
                sent=cold.sent[h].tolist(),
            )
            assert actual == original["sites"][str(h)]
        # Include the original cold journals of every home participating in the
        # apparatus. The independent reader can verify clocks and ticket ordinals.
        roster = RING + GATES
        cold_words = {str(h): cold.words(h).tobytes().hex() for h in roster}
        arms = {}
        start = checkpoint(cold)
        for mask in range(16):
            source = settle(cold, grants(mask, SWITCHES, "location"))
            assert (
                since(source, start)
                == original["modes"]["location"]["runs"][str(mask)]["words"]
            )
            arms[mask] = {
                "open40": survey(source, 13, 40),
                "open8": survey(source, 13, 8),
                "hold30": survey(source, 13, 40, stop=30),
            }
        out[seed] = dict(coldWords=cold_words, arms=arms)
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "held-books.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("96 native first-catcher exposures and their source prefixes reproduced.")
