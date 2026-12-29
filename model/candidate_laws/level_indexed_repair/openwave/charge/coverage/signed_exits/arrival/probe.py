"""Challenge the receiver at the instant of credit on a copy, then release freely."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "acquire.py"))
advance, reserve, date, tapes = (
    lab[k] for k in ("advance", "reserve", "date", "tapes")
)
sites = range(38)


def active(bank, v, reverse):
    fork = reserve(bank, [v])
    entered = date(bank)
    advance(fork, [v], reverse=reverse)
    assert fork.settled and fork.funding_log[v, int(entered[v])] == (1,)
    log = list(fork.journal(v))[int(entered[v]) + 1 :]
    assert log[0]["grantsSincePrevious"] == [1]
    return [{j: x for j, x in tapes(fork, sites, entered).items() if x}, log]


def collect():
    cold = lab["lab"]["R"]["LAB"]["native_open"](5007, False)
    output = []
    for u in sites:
        bank = reserve(cold, [u])
        advance(bank, [u], limit=0)
        cuts = []
        while not bank.settled:
            before = bank.credit.copy()
            bank.advance(limit=1)
            if bank.credit.sum() > before.sum():
                (v,) = [i for i in sites if bank.credit[i] != before[i]]
                assert bank.stock[v] == 2
                cuts.append(
                    [
                        v,
                        int(bank.credit[v]),
                        active(bank, v, False),
                        active(bank, v, True),
                    ]
                )
        output.append(cuts)
    assert sum(map(len, output)) == 1841
    return output


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "active.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("3,682 active receiver tests reproduced.")
