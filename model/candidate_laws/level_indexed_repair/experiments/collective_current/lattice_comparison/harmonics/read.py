"""Read the 334-grant schedules without the simulator or hidden hands."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path

ARCHIVE = Path(__file__).with_name("books.json.gz")
DIGEST = "bef0cf878354e0a4aabde10b968ae6fafab22ea0e57519fb49c62e5cd9c4d4c8"
WORKERS = range(38)
REFERENCE = [19, 0, 5, 6, 0, 20]
WEIGHTS = ((0, 3, 12, 3, 0), (1, 0, 16, 0, 1))
TARGETS = [[78, 87, 78, 297, 288, 72], [99, 116, 24, 326, 309, 26]]


def receipts(words, order):
    return [order[op % 8 - 3] for op in words if op % 8 >= 3]


def opening(panel):
    """Repeat the initial settlement from its declared inputs, both lanes."""
    near, priority = panel["near"], panel["priority"]
    for u in WORKERS:
        nb = [v for v in near[u] if v != 40]
        assert all(u in near[v] and u % 2 != v % 2 for v in nb)
        assert priority[u] == sorted(nb, reverse=panel["reversePriority"]) + [-1] * (
            3 - len(nb)
        )
    hand, labels = panel["initialHand"].copy(), panel["initialMask"].copy()
    load = [4] * 38
    tape = [bytearray() for _ in WORKERS]
    lane = quiet = 0
    for _ in range(10000):
        pending = {}
        for u in range(lane, 38, 2):
            for _ in range(min(3, load[u] - 1)):
                side = hand[u]
                tape[u].append(8 * labels[u] + side)
                v = near[u][side]
                pending[u, v] = labels[u]
                load[u] -= 1
                hand[u] = (side + 1) % 3
        for v in range(1 - lane, 38, 2):
            for slot, u in enumerate(priority[v]):
                if (u, v) in pending:
                    tape[v].append(8 * pending[u, v] + 3 + slot)
                    load[v] += 1
                    labels[v] |= pending[u, v]
        quiet = 0 if pending else quiet + 1
        lane = 1 - lane
        if quiet == 2:
            break
    assert quiet == 2 and load == [1] * 38 and labels == [31] * 38
    assert [w.hex() for w in tape] == panel["opening"]
    return hand, list(map(len, tape)), len(receipts(tape[1], priority[1]))


def replay(panel, start, j, m):
    """Recompute all 38 compact grant windows and worker 1's dates."""
    record = panel["runs"][j][m]
    words = [bytes.fromhex(w) for w in record["words"]]
    near, priority = panel["near"], panel["priority"]
    ready, versions, credit = start
    hand = ready.copy()
    tape = [bytearray() for _ in WORKERS]
    dates = [credit]
    grants = [0] * (6 - j) + [1] * j + [0] * (4 - m) + [1] * m + [0] * 324
    for source, admission in zip(grants, record["grants"], strict=True):
        assert admission == [source, versions[source] + len(tape[source])]
        # A single free surplus with all sites occupied. Check the
        # sender's issue and the corresponding working receipt.
        u = source
        for _ in range(10000):
            d = hand[u]
            hand[u] = (d + 1) % 3
            tape[u].append(248 + d)
            v = near[u][d]
            if v == 40:
                break
            tape[v].append(251 + priority[v].index(u))
            credit += v == 1
            u = v
        else:
            raise AssertionError("trip failed to reach collection")
        dates.append(credit)
    assert words == tape and dates == record["credit1"]
    # Decode payers from 1's receipt book, apart from the routing calculation.
    payers = receipts(words[1], priority[1])
    assert len(payers) == dates[-1] - dates[0]
    assert dates[172] - dates[10] == dates[334] - dates[172] == 147
    word = payers[dates[10] - dates[0] :]
    assert len(word) == 294 and word[:147] == word[147:]
    assert Counter(word[:147]) == {2: 49, 4: 49, 10: 49}
    same = sum(a == b for a, b in zip(word[:147], word[1:148], strict=True))
    return dict(dates=dates, payers=payers, word=word, repeats=same)


def audit():
    raw = ARCHIVE.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    first, second = json.loads(decompress(raw))
    assert not first["reversePriority"] and second["reversePriority"]
    results = []
    for p in (first, second):
        assert len(p["runs"]) == 6 and all(len(row) == 5 for row in p["runs"])
        start = opening(p)
        results.append([[replay(p, start, j, m) for m in range(5)] for j in range(6)])
    assert results[0] == results[1]
    rows = results[0]
    counts = [[arm["repeats"] for arm in row] for row in rows]
    assert counts == [[REFERENCE[(j + m) % 6] for m in range(5)] for j in range(6)]
    weighted = [
        [sum(n * c for n, c in zip(w, row, strict=True)) for row in counts]
        for w in WEIGHTS
    ]
    assert weighted == TARGETS
    return rows, counts, weighted


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    rows, counts, weighted = audit()
    print(
        "worker 1 credit after ten deposits",
        [[a["dates"][10] for a in row] for row in rows],
    )
    print("repeats", counts)
    print("weighted totals", weighted)
