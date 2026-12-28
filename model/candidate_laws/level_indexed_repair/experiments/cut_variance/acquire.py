"""Native factorial experiment on the current through a working contact."""

import argparse
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement, prepare  # noqa: E402

CALIBRATION = (0, 1, 2, 4, 8)


def settle(bank, grants):
    if not grants:
        return bank
    run = reserve(bank, grants)
    advance_reserved(run, grants)
    assert run.settled and (run.stock[run.a.active] == 1).all()
    return run


def switches(bank):
    pairs = []
    for h in range(0, bank.a.sink, 2):
        if not bank.a.active[h]:
            continue
        used = {v for _, v in pairs}
        alternative = next(
            (int(v) for v in bank.near[h] if v != bank.a.sink and v not in used), None
        )
        if alternative is not None:
            pairs.append((h, alternative))
        if len(pairs) == 4:
            return pairs
    raise ValueError("The preparation needs four disjoint source pairs")


def ports(bank):
    edges = []
    for u in np.flatnonzero(bank.a.active):
        for side, v in enumerate(bank.near[u]):
            if u < v < bank.a.sink:
                (back,) = np.flatnonzero(bank.near[v] == u)
                edges.append((int(u), int(v), side, int(back)))
    return sorted(edges)


def grants(mask, pairs, mode):
    if mode == "present":
        return [u for i, (u, _) in enumerate(pairs) if mask & (1 << i)]
    return [v if mask & (1 << i) else u for i, (u, v) in enumerate(pairs)]


def enroll(edges, exc, singles):
    ranked = []
    for i, (u, v, side, back) in enumerate(edges):
        if u in exc or v in exc:
            continue
        slopes = [singles[mask][i] - singles[0][i] for mask in CALIBRATION[1:]]
        sizes = [abs(s) for s in slopes if s]
        if len(sizes) >= 2:
            ranked.append((len(set(sizes)) != 1, u, v))
    return list(min(ranked)[1:]) if ranked else None


def paid_words(base, run):
    old_pos = base.debit + base.credit
    new_pos = run.debit + run.credit
    return {
        str(h): run.words(h)[old_pos[h] : new_pos[h]].tobytes().hex()
        for h in map(int, np.flatnonzero(new_pos != old_pos))
    }


def release_probe(parent, site):
    run = settle(parent, [site])
    entry = int(parent.debit[site] + parent.credit[site])
    word = int(run.words(site)[entry])
    side = word & 7
    assert side == parent.hand[site]
    peer = int(parent.near[site, side])
    receipt = None
    if peer != parent.a.sink:
        offset = int(parent.debit[peer] + parent.credit[peer])
        (slot,) = np.flatnonzero(parent.priority[peer] == site)
        received = int(run.words(peer)[offset])
        assert received == (word & ~7) + 3 + slot
        receipt = [peer, int(parent.credit[peer]) + 1, offset + 1, received]
    return dict(
        home=site,
        credit=int(parent.credit[site]),
        entry=entry + 1,
        word=word,
        side=side,
        ordinal=int(parent.sent[site, side]) + 1,
        payee=peer,
        receipt=receipt,
    )


def acquire(level, seed):
    bank = Settlement(
        prepare(level, seed=seed, stock=4, reverse_priority=True)
    ).advance()
    pairs, edges = switches(bank), ports(bank)
    exc = {h for pair in pairs for h in pair}
    assert len(exc) == 8
    sites = list(map(int, np.flatnonzero(bank.a.active)))
    doc = dict(
        level=level,
        seed=seed,
        sourcePairs=pairs,
        sink=bank.a.sink,
        sites={
            str(h): dict(
                near=bank.near[h].tolist(),
                priority=bank.priority[h].tolist(),
                hand=int(bank.hand[h]),
                credit=int(bank.credit[h]),
                debit=int(bank.debit[h]),
                sent=bank.sent[h].tolist(),
            )
            for h in sites
        },
        modes={},
    )
    for mode in ("location", "present"):
        rows = {}
        singles = {}
        for mask in CALIBRATION:
            r = settle(bank, grants(mask, pairs, mode))
            sent = r.sent - bank.sent
            singles[mask] = [int(sent[u, i] - sent[v, j]) for u, v, i, j in edges]
        chosen = enroll(edges, exc, singles)
        for mask in range(16):
            r = settle(bank, grants(mask, pairs, mode))
            rows[str(mask)] = dict(
                words=paid_words(bank, r),
                probe=release_probe(r, chosen[0]) if chosen else None,
            )
        doc["modes"][mode] = dict(probeLink=chosen, runs=rows)
        print(level, seed, mode, chosen, flush=True)
    return doc


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("level", type=int, choices=(0, 3, 202))
    parser.add_argument("seed", type=int, choices=(1499, 1500))
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Verification requires assertions")
    args = parser.parse_args()
    data = acquire(args.level, args.seed)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / f"books-{args.level}-{args.seed}.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw
