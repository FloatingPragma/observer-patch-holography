"""One ordinary, fresh payment on each terminal compensated source book."""

import argparse
from collections import Counter, deque
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire_work import (  # noqa: E402
    LEAVES,
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    prepare,
    reserve,
    settle,
    since,
    switches,
)
from read_work import load  # noqa: E402


def shoot(parent, h, v):
    bank = reserve(parent, [h])
    assert all(site not in (h, v) for site, _ in parent.funding_log)
    cut = checkpoint(bank)
    assert bank.stock[h] == bank.stock[v] == 1
    slot = int(bank.hand[h])
    assert int(bank.near[h, slot]) == v
    prior = bank.known[v].tolist()
    carried = bank.known[h].tolist()
    advance_reserved(bank, [h], limit=0)
    assert bank.stock[h] == 2 and not since(bank, cut)
    # Until the first debit only the launch home has a spare unit. The first
    # eligible ordinary service both issues and delivers that unit.
    while bank.debit[h] == parent.debit[h]:
        advance_reserved(bank, limit=1)
    raw = since(bank, cut)
    assert set(raw) == {str(h), str(v)} and all(len(w) == 2 for w in raw.values())
    assert bank.stock[h] == 1 and bank.stock[v] == 2
    donor, receiver = [deque(bank.journal(i), maxlen=1)[0] for i in (h, v)]
    assert donor["kind"] == "debit" and receiver["kind"] == "credit"
    assert donor["contact"] == receiver["contact"]
    assert donor["grantsSincePrevious"] == [1]
    assert donor["packetLabels"] == receiver["packetLabels"]
    assert "latestForeignCredit" not in donor and "latestForeignCredit" not in receiver
    assert bank.known[v].tolist() == [
        max(a, b) for a, b in zip(carried, prior, strict=True)
    ]
    return dict(
        words=raw,
        senderBefore=carried,
        receiverBefore=prior,
        receiverAfter=bank.known[v].tolist(),
        journals=[donor, receiver],
    )


def run():
    held = load(HERE.parents[1] / "books.json.gz")
    compensated = load(HERE.parent / "books.json.gz")
    cold = Settlement(prepare(202, seed=1502, stock=4, reverse_priority=True)).advance()
    pairs = switches(cold)
    rows = {}
    for m in range(16):
        first = settle(cold, grants(m, pairs, "location"))
        assert (
            since(first, checkpoint(cold))
            == held["modes"]["location"]["runs"][str(m)]["words"]
        )
        marks = {h: 2 for h in LEAVES}
        complement = grants(15 - m, pairs, "location")
        bank = reserve(first, Counter(complement) + Counter(marks))
        advance_reserved(bank, marks, limit=0)
        advance_reserved(bank, complement)
        assert bank.settled
        assert since(bank, checkpoint(first)) == compensated[str(m)]["second"]
        rows[str(m)] = {str(h): shoot(bank, h, v) for h, v in ((35, 56), (54, 33))}
    for h in ("35", "54"):
        base = rows["0"][h]
        for row in rows.values():
            assert (
                row[h]["words"] == base["words"]
                and row[h]["journals"] == base["journals"]
            )
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    text = json.dumps(run(), sort_keys=True, separators=(",", ":")) + "\n"
    path = HERE / "shots.json"
    if args.record:
        path.write_text(text)
    assert path.read_text() == text
    print("32 one-payment native continuations and their two local records verified.")
