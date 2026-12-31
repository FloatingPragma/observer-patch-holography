"""Fresh calibration purchases before mounting the source clock."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "source_race.py"))


def collect(buyers=(5, 46)):
    records = {}
    for bank, reverse in S["openings"]():
        for u in buyers:
            end, books, amounts = S["spend"](bank, {u: 97}, reverse)
            cut = int(bank.credit[u]+bank.debit[u])
            assert amounts == {str(u): 97} and end.settled
            assert end.funding_log[u, cut][-1] == 97
            row = dict(grant=[u, cut, 97], books=books)
            assert records.setdefault(str(u), row) == row
    addresses = {int(k) for row in records.values() for k in row["books"]}
    chart = {str(u): [bank.near[u].tolist(), bank.priority[u].tolist()] for u in addresses}
    return dict(records=records, chart=chart, sink=bank.a.sink)


def main(record):
    path = HERE / "payer_pulses.json.gz"
    data = collect()
    if record:
        with path.open("xb") as f:
            raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
            f.write(gzip.compress(raw, mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    main(parser.parse_args().record)
