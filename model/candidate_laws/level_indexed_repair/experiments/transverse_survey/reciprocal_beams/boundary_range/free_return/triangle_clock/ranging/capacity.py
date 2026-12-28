"""Compare a single remote grant with a fully funded remote reply on the same calls."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from calls import (  # noqa: E402
    CLOCKS,
    PAIRS,
    PERIODS,
    Settlement,
    checkpoint,
    grants,
    prepare,
    settle,
    since,
    source_archive,
    trial,
)

reader = run_path(str(HERE / "read.py"))


def run(held):
    cases = reader["load"](HERE / ("held-books.json.gz" if held else "books.json.gz"))
    out = {}
    for seed in (1502, 1503) if held else (1501,):
        archive = source_archive(seed)
        cold = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        for m in range(16):
            source = settle(cold, grants(m, PAIRS, "location"))
            assert (
                since(source, checkpoint(cold))
                == archive["modes"]["location"]["runs"][str(m)]["words"]
            )
            sites = reader["site_books"](seed, m)
            for h, clock in CLOCKS.items():
                key = f"{seed}/{m}/{h}"
                quiet = reader["book"](cases[key]["quiet"]["words"])
                named, _ = reader["observer"](sites, quiet, h, clock)
                # The mounted comparator reads incoming device slots. The independent
                # reader identifies payers, so translate using this receiver’s table.
                template = [
                    tuple(3 + sites[h]["priority"].index(v) for v in word)
                    for word in named
                ]
                arms = {}
                for n in (1, 3 * PERIODS):
                    arms[str(n)], _ = trial(source, h, "reply", template, answer=n)
                if m == 0:
                    twice, _ = trial(source, h, "reply", template, answer=6 * PERIODS)
                    assert twice == arms[str(3 * PERIODS)]
                out[key] = arms
    return out


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    ap.add_argument("--held", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    out = HERE / (
        "held-capacity-books.json.gz" if args.held else "capacity-books.json.gz"
    )
    raw = json.dumps(run(args.held), sort_keys=True, separators=(",", ":")).encode()
    if args.record:
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("Single and saturated replies replayed, including doubled-dose controls.")
