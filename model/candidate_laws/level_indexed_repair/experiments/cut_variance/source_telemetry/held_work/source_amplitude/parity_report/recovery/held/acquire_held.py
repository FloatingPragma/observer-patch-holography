"""Acquire a held opening, including the cold counters needed to verify its tickets."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire_code import (
    Settlement,
    checkpoint,
    grants,
    prepare,
    settle,
    since,
    transmit,
)
from acquire import switches


def run():
    bank = Settlement(prepare(202, seed=1502, stock=4, reverse_priority=True)).advance()
    pairs = switches(bank)
    assert pairs == [(0, 3), (2, 9), (4, 13), (6, 1)]
    sites = {
        str(h): {
            "near": bank.near[h].tolist(),
            "priority": bank.priority[h].tolist(),
            "sent": bank.sent[h].tolist(),
            "credit": int(bank.credit[h]),
            "debit": int(bank.debit[h]),
            "hand": int(bank.hand[h]),
        }
        for h in range(bank.a.sink)
        if bank.a.active[h]
    }
    records, reports = {}, {}
    for m in range(16):
        source = settle(bank, grants(m, pairs, "location"))
        records[str(m)] = {"words": since(source, checkpoint(bank))}
        reports[f"1502/{m}"] = {
            mode: transmit(source, bits)
            for mode, bits in (("blank", ()), ("only4", (4,)), ("both", (4, 0)))
        }
    return dict(sites=sites, modes={"location": {"runs": records}}, reports=reports)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Held opening 1502: 16 source clearings and 48 native measurement continuations verified."
    )
