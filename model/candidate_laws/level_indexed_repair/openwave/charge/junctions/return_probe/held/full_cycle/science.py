"""Acquire the frozen full-cycle witnesses and check them with the native kernel."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire import native_open  # noqa: E402
from continuation import advance_reserved, reserve  # noqa: E402
from predict import packed, read  # noqa: E402


def acquire(cold, source, hub):
    funding = Counter({hub: 163})
    if source is not None:
        funding[source] += 1
    bank = reserve(cold, funding)
    begin = bank.credit + bank.debit
    if source is not None:
        advance_reserved(bank, [source])
    start = bank.credit + bank.debit
    cuts = []
    for _ in range(162):
        advance_reserved(bank, [hub])
        assert bank.settled
        cuts.append(int(bank.credit[hub] + bank.debit[hub] - start[hub]))
    end = bank.credit + bank.debit
    advance_reserved(bank, [hub])
    assert bank.settled and not bank.remaining

    def segment(a, b):
        return [bank.words(u)[a[u] : b[u]].tobytes().hex() for u in range(38)]

    return {
        "launch": segment(begin, start),
        "cycle": segment(start, end),
        "localEnds": cuts,
        "closing": bank.words(hub)[end[hub] :].tobytes().hex(),
        "localAdmissions": [
            [int(v), a] for (u, v), a in bank.funding_log.items() if u == hub
        ],
    }


def collect():
    forecast = (HERE / "readings.json").read_bytes()
    chosen = json.loads(forecast)["selectedCases"]
    cal = read("calibration.json.gz")
    requests = sorted(
        {
            (c["seed"], c["reverse"], h, 38 if d is None else d)
            for c in chosen.values()
            for h in c["hubs"]
            for d in c["origins"]
        }
    )
    records = []
    for seed, rev in sorted({r[:2] for r in requests}):
        cold = native_open(seed, rev)
        opening = next(
            row
            for row in cal["openings"]
            if (row["seed"], row["reverse"]) == (seed, rev)
        )
        assert [cold.words(i).tobytes().hex() for i in range(38)] == opening["books"]
        for _, _, hub, d in (r for r in requests if r[:2] == (seed, rev)):
            donor = d if d < 38 else None
            records.append(
                dict(
                    seed=seed,
                    reverse=rev,
                    hub=hub,
                    donor=donor,
                    **acquire(cold, donor, hub),
                )
            )
    return {"forecastSHA256": sha256(forecast).hexdigest(), "records": records}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    raw = packed(collect())
    dest = HERE / "books.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("All selected native cycle books and admission marks reproduced.")
