"""Acquire restored source cycles and complete working triples on three whole spheres."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
LAB, reserve, advance = (BASE[k] for k in ("LAB", "reserve", "advance"))
mounted = BASE["PROBE"]["mounted"]
PLACEMENTS = {
    19: (1, (0, 2, 6, 7, 9, 12)),
    16: (79, (2, 6, 7, 9, 12)),
    15: (82, (6, 7, 12)),
}


def tapes(bank, ids, before):
    return {str(u): bank.words(u)[int(before[u]) :].tobytes().hex() for u in ids}


def collect():
    data = {}
    covered = set()
    for drain, (placement, homes) in PLACEMENTS.items():
        cold = (
            LAB["native_open"](5007, False)
            if placement == 1
            else LAB["Settlement"](
                LAB["prepare"](0, placement=placement, seed=5007, stock=4)
            ).advance()
        )
        assert cold.a.fallback_collector == drain
        ids = [u for u in range(40) if cold.a.active[u]]
        start = cold.credit + cold.debit
        assert all(cold.stock[u] == 1 for u in ids)
        row = {
            "placement": placement,
            "roster": {
                str(u): [cold.near[u].tolist(), cold.priority[u].tolist()] for u in ids
            },
            "cold": {str(u): cold.words(u).tobytes().hex() for u in ids},
            "sources": {},
            "turns": {},
        }
        for home in homes:
            for u in (2 * home, 2 * home + 1):
                dose = 162 if home == 0 else 6480
                b = reserve(cold, {u: dose})
                advance(b, {u: dose})
                assert b.settled and all(
                    b.hand[v] == cold.hand[v] and b.stock[v] == 1 for v in ids
                )
                cut = int(start[u])
                assert b.funding_log[u, cut] == (dose,)
                row["sources"][str(u)] = {
                    "dose": dose,
                    "clock": [int(cold.credit[u]), int(b.credit[u])],
                    "admissionEntry": cut,
                    "words": tapes(b, ids, start),
                }
        for u in ids:
            if u in covered or 40 in cold.near[u]:
                continue
            b = reserve(cold, {u: 3})
            advance(b, {u: 3}, limit=0)
            for _ in range(3):
                assert mounted(b, u) == 0
            assert mounted(b, u) == 8
            row["turns"][str(u)] = {v: x for v, x in tapes(b, ids, start).items() if x}
            covered.add(u)
        data[str(drain)] = row
    assert covered == set(range(40))
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    if not __debug__:
        raise SystemExit("Enable assertions")
    create = cli.parse_args().record
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "receipts.json.gz"
    if create and not archive.exists():
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "Twenty-eight restored source batches and forty working full turns reproduced."
    )
