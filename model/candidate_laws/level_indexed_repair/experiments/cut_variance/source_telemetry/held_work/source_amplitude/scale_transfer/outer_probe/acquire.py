"""Run successive free payments to a held outer cut on the 243 prior clearings."""

import argparse
from array import array
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[4]
sys.path.insert(0, str(CUT / "source_telemetry/held_work"))
from measure import (  # noqa: E402
    Settlement,
    advance_reserved,
    checkpoint,
    pay,
    prepare,
    reserve,
    since,
)
from acquire import settle, switches  # noqa: E402

sys.path.insert(0, str(CUT.parent))
from cut_variance.shared.measure import rims  # noqa: E402

DOSES = (26, 33, 88, 89, 126, 133, 134)
MARKS = {105: DOSES, 91: (8,), 113: (8,)}


def beam(source, interior, emitters, brackets):
    funding = {}
    for h in emitters:
        funding[h] = funding.get(h, 0) + 1
    for h, gates in brackets.items():
        funding[h] = 2 * len(gates)
    assert not set(brackets) & interior
    bank = reserve(source, funding)
    origin = checkpoint(bank)
    logs = {str(h): [] for h in brackets}
    hand = bank.hand.tolist()
    near = bank.near.tolist()
    for n, launcher in enumerate(emitters, 1):
        gated = [h for h, doses in brackets.items() if n in doses]
        advance_reserved(bank, [launcher, *gated], limit=0)
        begin = {h: int(bank.credit[h] + bank.debit[h]) for h in gated}
        path = array("i")
        h = launcher
        while h in interior:
            path.append(h)
            side = hand[h]
            hand[h] = (side + 1) % 3
            h = near[h][side]
        pay(bank, path)
        if gated:
            advance_reserved(bank, gated, limit=0)
        for v in gated:
            end = int(bank.credit[v] + bank.debit[v])
            logs[str(v)].append([begin[v], end])
            assert end - begin[v] == int(v == h)
    assert not bank.remaining
    assert sum(funding.values()) == int(bank.stock.sum() - source.stock.sum())
    assert all(int(bank.stock[h]) == 1 for h in interior)
    for h, doses in brackets.items():
        from collections import Counter

        marked = Counter()
        for (home, version), units in bank.funding_log.items():
            if home != h:
                continue
            prior = getattr(source, "funding_log", {}).get((h, version), ())
            for amount in units[len(prior) :]:
                assert amount == 1
                marked[version] += 1
        assert marked == Counter(v for pair in logs[str(h)] for v in pair)
    return dict(words=since(bank, origin), marks=logs)


def acquire():
    previous = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    out = {}
    for seed in (1499, 1500, 1501):
        cold = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        native = (
            CUT
            / ("nested_sources" if seed == 1501 else "")
            / f"books-202-{seed}.json.gz"
        )
        doc = json.loads(gzip.decompress(native.read_bytes()))
        sites = {int(h): v for h, v in doc["sites"].items()}
        region, doors = list(rims(sites, doc["sink"]))[8]
        assert len(region) == 145 and len(doors) == 57
        pairs = switches(cold)
        result = {}
        for pattern, words in previous[str(seed)].items():
            grants = [
                pair[int(d) - 1]
                for pair, d in zip(pairs, pattern, strict=True)
                if d != "0"
            ]
            source = settle(cold, grants)
            assert since(source, checkpoint(cold)) == words
            result[pattern] = beam(source, region, [0] * 134, MARKS)
            if seed == 1501 and pattern in ("1111", "1211"):
                donor = 9 if pattern == "1111" else 2
                result[pattern]["compensated"] = beam(
                    source, region, [0] * 8 + [donor], {91: (8,), 113: (8,)}
                )
        out[str(seed)] = result
        print(f"{seed}: 81 source windows and probe trains", flush=True)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("243 native beam trains and two compensated branches replayed.")
