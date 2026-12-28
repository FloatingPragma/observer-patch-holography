"""Run a funded, mounted readout on the original source clearings."""

import argparse
from array import array
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from disjoint_cuts import A, B, CUT

sys.path.insert(0, str(CUT / "source_telemetry/held_work"))
from measure import (
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    pay,
    prepare,
    reserve,
    since,
)
from acquire import settle


def tree(near, region, root):
    todo = [root]
    children = {root: []}
    for home in todo:
        for peer in sorted(map(int, near[home])):
            if peer in region and peer not in children:
                children[home].append(peer)
                children[peer] = []
                todo.append(peer)
    assert set(todo) == region
    return children, list(reversed(todo))


def transfers_at(bank, home, peer, start=0):
    side = list(bank.near[home]).index(peer)
    slot = list(bank.priority[home]).index(peer) + 3
    codes = bank.words(home)[start:] & 7
    return int(np.count_nonzero(codes == side)), int(np.count_nonzero(codes == slot))


def continue_query(source, mode, source_reading_at=None):
    roots = ((A, 15, 30), (B, 30, 15))
    participants = A | B
    # Each home gets 12 start + 1 turn grant. The two roots also get
    # a grant opening their echo register and another closing it.
    budget = {h: 13 + 2 * (h in (15, 30)) for h in participants}
    bank = reserve(source, budget)
    start = checkpoint(bank)
    if source_reading_at is None:
        source_reading_at = {h: start[h] for h in (0, 2, 4, 6)}
    advance_reserved(bank, {h: 12 for h in participants}, limit=0)
    for region, root, _ in roots:
        children, order = tree(bank.near, region, root)
        for h in order:
            advance_reserved(bank, [h], limit=0)
            count = 0
            if h in (0, 2, 4, 6):
                prior = bank.words(h)[: source_reading_at[h]] & 7
                receipts = int(np.count_nonzero(prior >= 3))
                count = len(prior) - 2 * receipts - 3
                assert count in (0, 1)
                if mode == "blank" or (mode == "silence4" and h == 4):
                    count = 0
            for child in children[h]:
                _, received = transfers_at(bank, h, child, start[h])
                assert 1 <= received <= 3
                count += received - 1
            assert 0 <= count <= 2
            pay(bank, array("i", [h]) * (3 * (1 + count)))

    for h in (15, 30):
        advance_reserved(bank, [h], limit=0)
    across = checkpoint(bank)
    main = since(bank, start)
    decoded = {}
    for _, h, peer in roots:
        own, other = transfers_at(bank, h, peer, start[h])
        assert 1 <= own <= 3 and 1 <= other <= 3
        decoded[h] = (own + other - 2) % 2
    for h in (15, 30):
        if mode != "missing15" or h != 15:
            pay(bank, array("i", [h]) * (3 * (1 + decoded[h])))
    for h in (15, 30):
        advance_reserved(bank, [h], limit=0)
    assert not bank.remaining
    assert bank.stock.sum() == source.stock.sum() + sum(budget.values())
    cuts = {str(h): [] for h in participants}
    for key, amounts in sorted(bank.funding_log.items()):
        h, version = key
        original = source.funding_log.get(key, ())
        assert amounts[: len(original)] == original
        fresh = amounts[len(original) :]
        if fresh:
            assert h in participants and version >= start[h]
            cuts[str(h)].append([version, list(fresh)])
    return bank, {"count": main, "echo": since(bank, across), "fundingCuts": cuts}


def run_query(source, mode):
    return continue_query(source, mode)[1]


def acquire():
    result = {}
    for seed in (1499, 1500, 1501):
        folder = CUT / "nested_sources" if seed == 1501 else CUT
        old = json.loads(
            gzip.decompress((folder / f"books-202-{seed}.json.gz").read_bytes())
        )
        opening = prepare(202, seed=seed, stock=4, reverse_priority=True)
        cold = Settlement(opening).advance()
        result[str(seed)] = {}
        for mask in range(16):
            source = settle(cold, grants(mask, old["sourcePairs"], "location"))
            original = old["modes"]["location"]["runs"][str(mask)]["words"]
            assert since(source, checkpoint(cold)) == original
            modes = ["report"]
            if seed == 1500:
                modes.extend(["silence4", "blank"])
                if mask == 0:
                    modes.append("missing15")
            for mode in modes:
                result[str(seed)][f"{mask}/{mode}"] = run_query(source, mode)
        print(seed, "clearings and query modes checked", flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions must be enabled")
    archive = HERE / "reports.json.gz"
    data = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    if args.record:
        archive.write_bytes(gzip.compress(data, mtime=0))
    assert data == gzip.decompress(archive.read_bytes())
