"""Operate the identical two-site probe on the marked ticket's own history."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path[:0] = [str(HERE), str(BASE / "shared_echo")]
from acquire_probe import MASKS, Settlement, paid_words, prepare, settle  # noqa: E402
from echo import cleared_source, events, np  # noqa: E402


def acquire():
    prior = json.loads(
        gzip.decompress((BASE / "shared/relay-books.json.gz").read_bytes())
    )
    cut = json.loads((BASE / "shared/readings.json").read_bytes())["202/1500"][
        "location"
    ][8]
    perimeter = cut["insideHomes"] + cut["outsideHomes"]
    graph = prepare(202, seed=1500, stock=4, reverse_priority=True)
    bank = Settlement(replace(graph, mask=graph.mask & np.uint8(7))).advance()
    out = {}
    for mode in ("truthful", "disabled"):
        out[mode] = {}
        for m in MASKS:
            old = {h: prior[mode][m].get(str(h), "") for h in perimeter}
            clear = cleared_source(bank, m, mode, old)
            trial = settle(clear, [26] * 11 + [144] * 10)
            target = [26, 0, 630]
            evidence = [
                next(row for row in events(clear, bank, h) if row[4] == target)
                for h in (26, 45)
            ]
            out[mode][m] = dict(ticket=evidence, words=paid_words(clear, trial))
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Checks require assertions")
    path = HERE / "tagged-paired.json.gz"
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Verified marked and disabled source records and their sixteen active continuations."
    )
