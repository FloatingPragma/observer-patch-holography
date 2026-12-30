"""Fork after the four reports. Deliver a question and buy one deadline task."""

from array import array
from collections import Counter
from itertools import product
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import acquire_work as rig  # noqa: E402


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def source(cold, m, held, old):
    pairs = rig.switches(cold)
    first = rig.settle(cold, rig.grants(m, pairs, "location"))
    assert rig.since(first, rig.checkpoint(cold)) == held["words"]
    other = rig.grants(15 - m, pairs, "location")
    marks = {h: 2 for h in rig.LEAVES}
    opening = rig.reserve(first, Counter(other) + Counter(marks))
    rig.advance_reserved(opening, marks, limit=0)
    rig.advance_reserved(opening, other)
    assert opening.settled
    assert rig.since(opening, rig.checkpoint(first)) == old["second"]
    return opening


def transmit(parent, original):
    # Run the parent's 18 hops up to the last report. No deadline grant yet.
    budget = Counter()
    for path in rig.PATHS:
        for h, v in zip(path, path[1:]):
            budget[h] += 3
            budget[rig.sponsor(parent, h, v)] += 3
            budget[v] += 1
    bank = rig.reserve(parent, budget)
    cuts = []
    for path in rig.PATHS:
        leaf = path[0]
        (mark,) = [
            c for (h, c), ns in parent.funding_log.items() if h == leaf and 2 in ns
        ]
        value = rig.source_bit(bank, leaf, mark)
        for h, v in zip(path, path[1:]):
            w = rig.sponsor(parent, h, v)
            cut = int(bank.credit[v] + bank.debit[v])
            rig.advance_reserved(bank, {h: 3, w: 3, v: 1}, limit=0)
            for sender in (h, w) if value else (w, h):
                rig.turn(bank, sender)
            value = int(rig.heard(bank, v, cut)[0] == h)
            cuts.append([h, w, v, cut])
    assert cuts == original["windows"] and not bank.remaining
    assert rig.since(bank, rig.checkpoint(parent)) == original["relay"]
    assert budget.total() == 126
    return bank


def read_30(bank, index):
    # Only locally marked receipt pairs. Index 6 alone suffices in the control.
    cuts = sorted(c for (h, c), ns in bank.funding_log.items() if h == 30 and 1 in ns)
    assert len(cuts) == 7
    word = bank.words(30)[cuts[index] : cuts[index] + 2]
    assert len(word) == 2 and all(int(b) % 8 >= 3 for b in word)
    pair = [int(bank.priority[30, int(b) % 8 - 3]) for b in word]
    assert sorted(pair) == [15, 47]
    return int(pair[0] == 15)


def decide(bank, use_memory):
    polarity = read_30(bank, 6)
    if not use_memory:
        return polarity
    x, y = read_30(bank, 1), read_30(bank, 2)
    task = 2 * read_30(bank, 4) + read_30(bank, 5)
    return (x, y, x ^ y)[task] ^ polarity


def ask(parent, task, polarity):
    bank = rig.reserve(parent, {15: 9, 47: 9, 30: 3})
    for b in (task // 2, task % 2, polarity):
        rig.advance_reserved(bank, {15: 3, 47: 3, 30: 1}, limit=0)
        for h in (15, 47) if b else (47, 15):
            rig.turn(bank, h)
    assert not bank.remaining
    return bank


def deliver(parent, memory, flip):
    # Same permissions and funding as the original deadline.
    early = decide(parent, memory) ^ flip
    grants = {30: 3, 76: 3}
    bank = rig.reserve(parent, grants)
    rig.advance_reserved(bank, grants, limit=0)
    initial = int(bank.debit[51])
    assert bank.stock[51] == 1
    if early:
        rig.turn(bank, 30)
    if bank.stock[51] > 1:
        rig.pay(bank, array("i", [51]))
    rig.turn(bank, 76)
    if not early:
        rig.turn(bank, 30)
    if bank.debit[51] == initial:
        rig.pay(bank, array("i", [51]))
    assert bank.debit[51] == initial + 1 and not bank.remaining
    return bank


def forward(bank):
    # Service diagnostic only. Front and tape are append-only histories.
    names = (
        "stock",
        "hand",
        "sent",
        "credit",
        "debit",
        "mask",
        "page",
        "offer",
        "ack",
        "known",
        "direct",
        "first",
    )
    return tuple(getattr(bank, k).tobytes() for k in names) + (
        int(bank.progress[0]) % 2,
        int(bank.progress[1]),
    )


def funding(bank):
    return sorted([int(h), int(v), list(ns)] for (h, v), ns in bank.funding_log.items())


def run():
    old = load(HERE.parent / "books.json.gz")
    held = load(HERE.parents[1] / "books.json.gz")["modes"]["location"]["runs"]
    cold = rig.Settlement(
        rig.prepare(202, seed=1502, stock=4, reverse_priority=True)
    ).advance()
    trials, ledger = {}, {}
    same = None
    after = None
    for m in ("1", "3", "5", "7"):
        start = source(cold, int(m), held[m], old[m])
        reports = transmit(start, old[m]["trials"]["true"])
        runs = trials[m] = {}
        for task, p in product(range(3), range(2)):
            posed = ask(reports, task, p)
            row = runs[str(2 * task + p)] = dict(
                ask=rig.since(posed, rig.checkpoint(reports)), arms={}
            )
            for mem, flip in product((0, 1), repeat=2):
                end = deliver(posed, mem, flip)
                assert int(end.stock.sum() - start.stock.sum()) == 153
                grants = funding(end)
                signature = forward(end)
                if same is None:
                    same = signature
                    totals = Counter(h for h, _, ns in grants for _ in range(sum(ns)))
                assert ledger.setdefault(m, grants) == grants
                assert (
                    Counter(h for h, _, ns in grants for _ in range(sum(ns))) == totals
                )
                assert same == signature
                row["arms"][f"{mem}{flip}"] = rig.since(end, rig.checkpoint(posed))
                cut = rig.checkpoint(end)
                end.advance()
                assert end.settled
                tail = rig.since(end, cut)
                if after is None:
                    after = tail
                assert tail == after
    return dict(trials=trials, funding=ledger, tail=after)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Require assertions. --record creates a missing archive.")
    path = HERE / "recall.json.gz"
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All 96 branches and their ordinary continuations agree with the archive.")
