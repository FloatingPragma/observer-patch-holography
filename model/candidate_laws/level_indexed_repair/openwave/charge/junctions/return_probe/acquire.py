"""Issue single paid challenges from the central receiver on each held preparation."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from continuation import reserve, advance_reserved  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402

N = 38
PERIOD = 162


def exposure(cold, hub, source):
    start = cold.credit + cold.debit
    funding = {hub: PERIOD + 1, source: 1}
    bank = reserve(cold, funding)
    advance_reserved(bank, [source])
    first = bank.credit + bank.debit
    observed = bank.words(hub)[start[hub] : first[hub]].tobytes().hex()
    dates = []
    for _ in range(PERIOD):
        advance_reserved(bank, [hub])
        assert bank.settled
        dates.append(int(bank.credit[hub] + bank.debit[hub] - first[hub]))
    end = bank.credit + bank.debit
    books = [bank.words(u)[first[u] : end[u]].tobytes().hex() for u in range(N)]
    advance_reserved(bank, [hub])
    close = bank.words(hub)[end[hub] :].tobytes().hex()
    return dict(science=observed, cycleBooks=books, gateEnds=dates, closing=close)


def run():
    data = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    out = []
    for row in data:
        if row["seed"] < 4000:
            continue
        seed, rev = row["seed"], row["reverse"]
        cold = Settlement(
            prepare(0, seed=seed, placement=1, stock=4, reverse_priority=rev)
        ).advance()
        assert all(
            cold.words(u).tobytes().hex() == raw for u, raw in enumerate(row["cold"])
        )
        for setup in row["setups"]:
            hub = setup["hub"]
            groups = {}
            for shot in setup["runs"]:
                if len(shot["donors"]) == 1 and shot["donors"][0] != shot["relay"]:
                    groups.setdefault(shot["relay"], []).append(shot["donors"][0])
            for leaf, others in groups.items():
                cases = {str(s): exposure(cold, hub, s) for s in [leaf, *others]}
                out.append(
                    dict(seed=seed, reverse=rev, hub=hub, leaf=leaf, cases=cases)
                )
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    raw = json.dumps(run(), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Verified the 162 paid pulses and the closing exposure for every eligible held group."
    )
