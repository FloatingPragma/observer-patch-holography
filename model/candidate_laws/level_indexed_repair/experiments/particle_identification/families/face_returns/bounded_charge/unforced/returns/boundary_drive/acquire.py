"""Drive the working partners of two panels of collecting doors and release all sites."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[5]
NATIVE = run_path(str(PI / "propagation/ordinary_front/work/acquire.py"))
METERS = run_path(str(HERE.parents[2] / "outlet_fraction/two_meters/read.py"))
SCALE = 8192
WATCH = (3048, 3225, 3227, 2877)


def acquire():
    opening = NATIVE["prepare"](202, stock=1)
    sites = np.flatnonzero(opening.active).tolist()
    outlets = [(u, k) for u in sites for k, v in enumerate(opening.near[u])
               if v == opening.sink]
    assert len(sites) == 6426 and len(outlets) == 430 and outlets == sorted(outlets)
    alternating, contiguous = METERS["masks"](outlets)
    records = {}
    for arm, panel in (("blank", set()), ("alternating", alternating), ("first-half", contiguous)):
        stocks = opening.stock.copy()
        # This is a supplied opening deposit for each enrolled terminal door.
        # Multiple doors at the same worker receive separate funding.
        for u, _ in panel:
            stocks[u] += SCALE
        bank = NATIVE["Settlement"](replace(opening, stock=stocks))
        print(f"{arm}: allocated {len(bank.tape):,} entries", flush=True)
        bank.advance()
        assert bank.settled and np.all(bank.stock[sites] == 1)
        assert bank.stock[opening.sink] == SCALE * len(panel)
        tallies = []
        for u in sites:
            tally = np.bincount(bank.words(u) & 7, minlength=6).tolist()
            assert len(tally) == 6 and tally[:3] == bank.sent[u].tolist()
            assert sum(tally[:3]) == bank.debit[u] and sum(tally[3:]) == bank.credit[u]
            tallies.append(tally)
        observed = {
            str(u): dict(
                words=bank.words(u).tobytes().hex(), credit=int(bank.credit[u]),
                debit=int(bank.debit[u]), opening=int(stocks[u]), closing=int(bank.stock[u]),
                hand=int(bank.hand[u]),
            ) for u in WATCH
        }
        records[arm] = dict(
            counts=tallies, watched=observed, collected=int(bank.stock[opening.sink]),
            closingHand=bank.hand[sites].tolist(), closingStock=bank.stock[sites].tolist(),
        )
        print(arm, {u: observed[str(u)]["debit"] for u in WATCH},
              "total debits", int(bank.debit.sum()), flush=True)
    return dict(
        level=opening.level, seed=opening.seed, placement=opening.placement,
        scale=SCALE, resident=1, sites=sites, openingHand=opening.hand[sites].tolist(),
        addresses={str(u): opening.address(u) for u in WATCH}, arms=records,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
