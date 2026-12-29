"""Count native issues and confirmed intakes per door during freely settled pulses."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
NATIVE = run_path(str(HERE.parents[3] / "propagation/ordinary_front/work/acquire.py"))


def capture(held):
    grants = 163840 if held else 32768
    opening = NATIVE["prepare"](202, stock=1)
    sites = [int(u) for u in np.flatnonzero(opening.active)]
    sink = opening.sink
    assert len(sites) == 6426
    result = dict(
        seed=1477,
        placement=1,
        grants=grants,
        sites=sites,
        hand=[int(opening.hand[u]) for u in sites],
        rows={},
    )
    for source in (639, 5929):
        stocks = opening.stock.copy()
        stocks[source] += grants
        for shift in (2,) if held else (0, 1):
            hands = (opening.hand + shift) % 3
            bank = NATIVE["Settlement"](
                replace(opening, stock=stocks, hand=hands)
            ).advance()
            assert (
                bank.settled
                and bank.stock[sink] == grants
                and np.all(bank.stock[sites] == 1)
            )
            counts = []
            # Each collector lacks a payee journal. Preserve the corresponding
            # first and last debits with actual local entry, credit and full byte.
            terminals = {}
            for u in sites:
                words = bank.words(u)
                ops = words & 7
                tally = np.bincount(ops, minlength=6).tolist()
                assert len(tally) == 6 and tally[:3] == bank.sent[u].tolist()
                assert sum(tally[3:]) == bank.credit[u]
                counts.append(tally)
                for door in np.flatnonzero(opening.near[u] == sink):
                    positions = np.flatnonzero(ops == door)
                    dates = []
                    if positions.size:
                        for i in (positions[0], positions[-1]):
                            dates.append(
                                [
                                    int(i + 1),
                                    int(np.count_nonzero(ops[:i] >= 3)),
                                    int(words[i]),
                                ]
                            )
                    terminals[f"{u}/{door}"] = dates
            key = f"{source}/{shift}"
            result["rows"][key] = dict(counts=counts, terminals=terminals)
            print(f"{key}: {int(bank.debit.sum())} issued payments", flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for held, filename in ((False, "books.json.gz"), (True, "held.json.gz")):
        path = HERE / filename
        raw = json.dumps(capture(held), sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
