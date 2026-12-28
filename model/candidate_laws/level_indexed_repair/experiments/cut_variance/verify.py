"""Decode bilateral journals and test composition on held joint sources."""

import argparse
from collections import Counter
from fractions import Fraction
import gzip
from itertools import product
import json
from math import prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
SINGLES = (1, 2, 4, 8)
MENUS = (((1, 2),) * 4, ((1, 3), (2, 5), (1, 4), (3, 5)))


def moment_table(probs):
    den = prod(d for _, d in probs)
    weights = [
        prod(p if mask & (1 << i) else d - p for i, (p, d) in enumerate(probs))
        for mask in range(16)
    ]
    return weights, den, [p * (d - p) * (den // d) ** 2 for p, d in probs]


def moments(xs, slopes, menu):
    weights, den, factors = menu
    total = sum(n * w for n, w in zip(xs, weights))
    obs = den * sum(n * n * w for n, w in zip(xs, weights)) - total * total
    return obs, sum(w * b * b for w, b in zip(factors, slopes)), den**2


def counts(book, sites, funded, sink):
    sent, received = {}, {}
    balances = Counter(funded)
    for key, encoded in book["words"].items():
        h = int(key)
        row = sites[h]
        out = [bytearray() for _ in range(3)]
        hand = row["hand"]
        for w in bytes.fromhex(encoded):
            side = w & 7
            if side < 3:
                assert hand == side
                hand = (hand + 1) % 3
                out[side].append(w >> 3)
                balances[h] -= 1
            else:
                u = row["priority"][side - 3]
                assert u >= 0
                received.setdefault((u, h), bytearray()).append(w >> 3)
                balances[h] += 1
        for side, data in enumerate(out):
            if data:
                sent[h, side] = data
    assert all(n == 0 for n in balances.values())
    losses = 0
    for (u, j), data in sent.items():
        v = sites[u]["near"][j]
        if v == sink:
            losses += len(data)
        else:
            assert data == received.pop((u, v))
    assert not received and losses == len(funded)
    return {key: len(value) for key, value in sent.items()}


def probe(book, h, sites, paid, sink):
    p = book["probe"]

    def totals(u):
        tx = sum(paid.get((u, j), 0) for j in range(3))
        rx = sum(
            paid.get((v, sites[v]["near"].index(u)), 0)
            for v in sites[u]["near"]
            if v != sink
        )
        return tx, rx

    tx, rx = totals(h)
    side = (sites[h]["hand"] + tx) % 3
    assert p["home"] == h and p["side"] == p["word"] % 8 == side
    assert p["ordinal"] == sites[h]["sent"][side] + paid.get((h, side), 0) + 1
    assert p["credit"] == sites[h]["credit"] + rx
    assert p["entry"] == p["credit"] + sites[h]["debit"] + tx + 1
    peer = p["payee"]
    assert peer == sites[h]["near"][side]
    if peer == sink:
        assert p["receipt"] is None
    else:
        tx, rx = totals(peer)
        assert p["receipt"] == [
            peer,
            sites[peer]["credit"] + rx + 1,
            sites[peer]["debit"] + sites[peer]["credit"] + rx + tx + 1,
            (p["word"] & ~7) + 3 + sites[peer]["priority"].index(h),
        ]


def analyze(doc, mode):
    sites = {int(h): r for h, r in doc["sites"].items()}
    edges = sorted(
        (u, v, j, sites[v]["near"].index(u))
        for u, r in sites.items()
        for j, v in enumerate(r["near"])
        if u < v < doc["sink"]
    )
    pairs = doc["sourcePairs"]
    excluded = {h for pair in pairs for h in pair}
    assert len(pairs) == 4 and len(excluded) == 8
    data = doc["modes"][mode]
    chosen = data["probeLink"]
    currents, destinations = [], []
    for mask in range(16):
        book = data["runs"][str(mask)]
        if mode == "present":
            inputs = [p[0] for i, p in enumerate(pairs) if mask & (1 << i)]
        else:
            inputs = [p[bool(mask & (1 << i))] for i, p in enumerate(pairs)]
        paid = counts(book, sites, inputs, doc["sink"])
        currents.append(
            [paid.get((u, i), 0) - paid.get((v, j), 0) for u, v, i, j in edges]
        )
        if chosen:
            probe(book, chosen[0], sites, paid, doc["sink"])
            destinations.append(book["probe"]["payee"])
    stats = Counter()
    examples = {}
    candidates = []
    menus = [moment_table(p) for p in MENUS]
    for (u, v, _, _), row in zip(edges, zip(*currents)):
        if u in excluded or v in excluded:
            continue
        b = [row[k] - row[0] for k in SINGLES]
        pred = [
            row[0] + sum(b[i] for i in range(4) if mask & (1 << i))
            for mask in range(16)
        ]
        additive = list(row) == pred
        sizes = [abs(x) for x in b if x]
        stats["outsideEdges"] += 1
        stats["nonlinear"] += int(not additive)
        stats["additiveSeveral"] += int(additive and len(sizes) >= 2)
        stats["additiveEqualNonzero"] += int(
            additive and len(sizes) >= 2 and len(set(sizes)) == 1
        )
        vv = [moments(row, b, m) for m in menus]
        for k, (obs, est, _) in enumerate(vv):
            stats[f"nonlinearVarianceMatchesMenu{k}"] += int(
                not additive and obs == est
            )
        if len(sizes) >= 2:
            candidates.append((len(set(sizes)) != 1, u, v))
        detail = dict(
            edge=[u, v],
            individual=b,
            readings=list(row),
            additiveForecast=pred,
            variance=[[str(Fraction(x, d)), str(Fraction(y, d))] for x, y, d in vv],
        )
        if additive and len(sizes) >= 2 and len(set(sizes)) == 1:
            examples.setdefault("equalContributors", detail)
        if not additive and len(sizes) >= 2:
            examples.setdefault("interaction", detail)
        if not additive and vv[0][0] == vv[0][1]:
            examples.setdefault("accidentalVariance", detail)
        if [u, v] == chosen:
            detail["nextProbePayees"] = destinations
            detail["sameCurrentDifferentPayee"] = next(
                (
                    [i, j]
                    for i in range(16)
                    for j in range(i)
                    if row[i] == row[j] and destinations[i] != destinations[j]
                ),
                None,
            )
            examples["enrolledProbe"] = detail
    assert chosen == (list(min(candidates)[1:]) if candidates else None)
    return dict(summary=dict(stats), examples=examples)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Verification requires assertions")
    args = parser.parse_args()
    results = {}
    for level, seed in product((0, 3, 202), (1499, 1500)):
        doc = json.loads(
            gzip.decompress((HERE / f"books-{level}-{seed}.json.gz").read_bytes())
        )
        assert (doc["level"], doc["seed"]) == (level, seed)
        for mode in ("location", "present"):
            key = f"{level}/{seed}/{mode}"
            results[key] = analyze(doc, mode)
            print(key, results[key]["summary"], flush=True)
    target = HERE / "readings.json"
    if args.record:
        target.write_text(json.dumps(results, indent=2) + "\n")
    else:
        assert results == json.loads(target.read_bytes())


if __name__ == "__main__":
    main()
