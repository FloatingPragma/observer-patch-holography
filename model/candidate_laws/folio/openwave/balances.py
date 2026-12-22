"""A prediction from sender balances on complete 80-home releases."""

from heapq import heapify, heappop, heappush
import json
from pathlib import Path
import sys

from . import account
from .. import candidate as law, readings

FILE = Path(__file__).with_suffix(".json")
OPENINGS = {20270718: (18, 8), 20270719: (21, 8), 20270720: (18, 9)}


def start(seed):
    amount, tab = OPENINGS[seed]
    row = [0] * 12
    row[0], row[2], row[tab] = -24, amount, 24 - amount
    return row * 80


def compare(board, pages):
    assert (
        law.deliver(board, pages, 0)
        == law.deliver(board, pages, board.cells - 1)
        == pages
    )
    visits, _, _ = readings.visits_from_pages(board, pages)
    peers = law.contacts(board)
    q = [x[0] for p in pages for x in p["accounts"]]
    t = sum(map(len, visits))
    # First reading uses payment copies on the sender's report only.
    excess = sum(e[2] - 1 for p in pages for e in p["sent"] if e[3] == 15)
    # The other reading uses final payment counts at the two ends of each contact.
    counts = [len(v) for v in visits]
    cost = account.endpoint(peers, counts)
    # Reconstruct the registered priority for the conditional calculation.
    # An arbitrary topological sort need not give predictable senders.
    paid = [0] * len(q)
    version = [0] * len(q)
    payments = [[] for _ in q]
    for p in pages:
        for e in p["sent"]:
            if e[3] == 15:
                payments[e[0]].append(e)

    def key(i):
        held = i % 12 in law.MARKS
        return held, paid[i] if held else 0, i

    live = [key(i) for i, b in enumerate(q) if b > 0]
    heapify(live)
    delta = variance = observed = 0
    for _ in range(t):
        *_, i = heappop(live)
        j, _, _, w = visits[i][paid[i]]
        version[i] += w
        version[j] += 1
        assert payments[i][paid[i]] == [i, version[i], q[i], 15, j, version[j], q[j]]
        assert q[i] > 0 and j in peers[i]
        observed += q[i] - 1
        values = [paid[u] for u in peers[i]]
        delta += 12 * paid[j] - sum(values)
        variance += 12 * sum(v * v for v in values) - sum(values) ** 2
        paid[i] += 1
        q[i] -= 1
        q[j] += 1
        if q[i] > 0:
            heappush(live, key(i))
        if q[j] == 1:
            heappush(live, key(j))
    assert not live and not any(q) and paid == counts and observed == excess
    assert delta == cost - 6 * t - 12 * excess
    return dict(
        digest=readings.digest(pages),
        steps=t,
        cost=cost,
        excess=excess,
        uncorrected=cost - 6 * t,
        residual=delta,
        predictable_variation=variance,
    )


def verify():
    board = law.federation(1)
    return {
        str(seed): compare(board, law.settle(board, start(seed), seed=seed))
        for seed in OPENINGS
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    result = verify()
    if sys.argv[1:] == ["--write"]:
        with FILE.open("x") as f:
            f.write(json.dumps(result, indent=1) + "\n")
    assert result == json.loads(FILE.read_text())
    print(result)
