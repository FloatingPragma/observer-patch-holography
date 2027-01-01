"""What can two receivers learn before comparing any other journals?"""

from bisect import bisect_left
from collections import Counter, deque
import gzip
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
A, B = 13, 50
PAIRS = (A, B)
PREDICTIONS = {
    (2, 18): "BAABBA", (48, 18): "BBAAAB",
    (2, 0): "ABABABA", (2, 2): "ABBAAB",
}


def address(home):
    return int(home[0])*2 + home[1]


def first(book):
    for row in book:
        if row["kind"] == "credit":
            return [address(row["peer"]), row["packetLabels"]]
    return []


def forecast(signal):
    if not signal:
        return "missing"
    return PREDICTIONS.get(tuple(signal), "refused")


def order(books):
    """Propagate only along local entries and matched tickets. Ignore all clock fields."""
    sent, taken = {}, {}
    after = {}
    ready = deque()
    for raw, rows in books.items():
        u = int(raw)
        assert address(rows[0]["owner"]) == u and rows[0]["kind"] == "opening"
        for k, row in enumerate(rows[1:], 1):
            assert row["version"] == k and row["previous"] == k-1
            payer, door, n = row["contact"]
            key = address(payer), door, n
            slot = u, k
            after[slot] = []
            if k > 1:
                after[u, k-1].append(slot)
            if row["kind"] == "credit":
                assert address(row["peer"]) == key[0] and key not in taken
                taken[key] = slot, row["packetLabels"]
            else:
                assert row["kind"] == "debit" and key[0] == u
                if k == 1:
                    ready.append(slot)
                if row["peer"] is not None:
                    assert key not in sent
                    sent[key] = slot, address(row["peer"]), row["packetLabels"]
    assert sent.keys() == taken.keys()
    for key, (source, peer, label) in sent.items():
        target, actual = taken[key]
        assert peer == target[0] and label == actual
        after[source].append(target)

    incoming = Counter(v for children in after.values() for v in children)
    past = {node: [0, 0] for node in after}
    marks = [[], []]
    visited = 0
    while ready:
        u, k = node = ready.popleft()
        assert incoming[node] == 0
        visited += 1
        counts = past[node]
        if u in PAIRS and books[str(u)][k]["kind"] == "credit":
            side = PAIRS.index(u)
            counts[side] += 1
            assert counts[side] == len(marks[side])+1
            marks[side].append(counts[1-side])
        for child in after[node]:
            prev = past[child]
            prev[0] = max(prev[0], counts[0])
            prev[1] = max(prev[1], counts[1])
            incoming[child] -= 1
            if incoming[child] == 0:
                ready.append(child)
    assert visited == len(after)
    return marks


def ranks(mine, peer):
    """First and last possible positions in the combined list of receipts."""
    assert mine == sorted(mine) and peer == sorted(peer)
    for i, learned in enumerate(mine, 1):
        upper = bisect_left(peer, i)
        assert 0 <= learned <= upper
        yield i + learned, i + upper


def comparison(marks):
    positions = {}
    unknown = 0
    for side, letter in enumerate("AB"):
        for lo, hi in ranks(marks[side], marks[1-side]):
            if side == 0:
                unknown += hi-lo
            if lo == hi:
                assert lo not in positions
                positions[lo] = letter
    if unknown:
        return "", unknown
    return "".join(positions[i] for i in range(1, 1+sum(map(len, marks)))), 0


def score(rows):
    counts = Counter()
    for row in rows:
        actual, ties = comparison(row["marks"])
        assert ties == 0
        signal = row["first"]
        if signal:
            assert "A" in actual and bool(signal[1] & 16) == actual.startswith("B")
        else:
            assert "A" not in actual
        answer = forecast(signal)
        outcome = answer if answer in ("missing", "refused") else (
            "hit" if answer == actual else "miss"
        )
        counts[outcome] += 1
    return counts


def route(books):
    """Independently follow one moving unit through the next unpaid entries."""
    assert all(r[0]["stock"] == 1 + (u == "1") for u, r in books.items())
    cursor = dict.fromkeys(books, 1)
    u = "1"
    visits = []
    while True:
        send = books[u][cursor[u]]
        assert send["kind"] == "debit"
        cursor[u] += 1
        if send["peer"] is None:
            break
        v = str(address(send["peer"]))
        take = books[v][cursor[v]]
        assert take["kind"] == "credit" and take["peer"] == send["owner"]
        assert take["contact"] == send["contact"]
        assert take["packetLabels"] == send["packetLabels"]
        cursor[v] += 1
        visits.append(int(v))
        u = v
    assert all(cursor[h] == len(rows) for h, rows in books.items())
    return visits


def flags(marks):
    """Retain just whether the newly learned peer count increased."""
    return tuple(tuple(b > a for a, b in zip([0] + row, row)) for row in marks)


def merge(bits):
    """Decode after comparing flags, assuming a single ordered path."""
    pending = [deque(row) for row in bits]
    answer = []
    if not any(pending):
        return ""
    side, = [k for k, row in enumerate(pending) if row and not row[0]]
    while any(pending):
        if not pending[side]:
            raise ValueError("Incompatible single-path reports")
        start = pending[side].popleft()
        assert start == bool(answer)
        answer.append("AB"[side])
        while pending[side] and not pending[side][0]:
            pending[side].popleft()
            answer.append("AB"[side])
        side = 1 - side
    return "".join(answer)


def load():
    return json.loads(gzip.decompress((HERE / "records.json.gz").read_bytes()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    data = load()
    for row in data["main"]:
        assert order(row["books"]) == row["marks"]
        print(row["case"], row["first"], comparison(row["marks"]))
    print("Third door", score(data["changes"]))
    print("Second spare", Counter(bool(comparison(r["marks"])[1]) for r in data["extra"]))
