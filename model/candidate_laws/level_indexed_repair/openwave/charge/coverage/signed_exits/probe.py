"""Compare one stored turn with a direct grant at its payee before a free work probe."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ACQ = run_path(str(HERE / "acquire.py"))
R, reserve, advance, mounted, tapes, date, IDS = (
    ACQ[k] for k in ("R", "reserve", "advance", "mounted", "tapes", "date", "IDS")
)
PAIRS = ((0, 3), (3, 12), (1, 4), (10, 19), (12, 15), (17, 26))


def install(cold, u, v, paid):
    # Buy preceding turns on both copies. Each preceding payee keeps its grant.
    prefix = (cold.near[u].tolist().index(v) - int(cold.hand[u])) % 3
    donor = u if paid else v
    bank = reserve(cold, [u] * prefix + [donor])
    for _ in range(prefix):
        advance(bank, [u], limit=0)
        assert mounted(bank, u) == 0
    assert bank.near[u, bank.hand[u]] == v
    advance(bank, [donor], limit=0)
    if paid:
        assert mounted(bank, u) == 0
    return bank, prefix


def collect():
    cold = R["LAB"]["native_open"](5007, False)
    result = []
    for u, v in PAIRS:
        for paid in (False, True):
            ready, k = install(cold, u, v, paid)
            trials = []
            for p in [None, *IDS]:
                funds = [] if p is None else [p]
                for reverse in (False, True):
                    bank = reserve(ready, funds)
                    advance(bank, funds, reverse=reverse)
                    assert bank.settled
                    trials.append([p, reverse, tapes(bank, IDS, date(ready))])
            result.append([u, v, k, paid, tapes(ready, IDS, date(cold)), trials])
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "work.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Six paid turns and their direct controls, 936 free releases reproduced.")
