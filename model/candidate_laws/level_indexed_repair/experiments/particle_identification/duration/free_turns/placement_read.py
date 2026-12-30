"""Audit the fifth receipt on the complete exterior perturbation panel."""

from collections import Counter, defaultdict, deque
from itertools import combinations
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "exchange_read.py"))
PREFIX = "00010502444043414542fc"


def observed(row, packets):
    tape = row["sites"]["0"][3]
    if not tape.startswith(PREFIX) or row["fronts"][0][:5] != [1, 1, 1, 4, 5]:
        return None
    mask = row["sites"]["0"][2]
    pages = [0]*10
    for i, (_, bits, offered, _, _) in enumerate(packets[:5], 1):
        more = mask | bits
        if more != mask and more in E["PAIRS"]:
            pages[E["PAIRS"].index(more)] = (i << 32) + 1
        mask = more
        pages = [x or y for x, y in zip(pages, offered, strict=True)]
    return tuple(pages)


def forecast(pages):
    mark = pages[E["PAIRS"].index(12)]
    if not mark:
        return 3
    if mark == (3 << 32) + 26:
        return 2
    return None


def load():
    raw = (HERE / "placement.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == "0031a42e17193f5f5de7d9f34634540096f44b2abd34bac803eb90893172e82b"
    data = json.loads(gzip.decompress(raw))
    assert len(data) == 2593
    return data


def main():
    data = load()
    known = {"original", "26/2", "37/2"}
    seen = defaultdict(dict)
    saved = defaultdict(dict)
    total = Counter()
    for key, row in data.items():
        packets, _, counts, _ = E["replay"](row)
        pages = observed(row, packets)
        if key in known:
            assert pages and forecast(pages) == counts[0][5] == (3 if key == "original" else 2)
        if pages is None:
            continue
        truth = counts[0][5]
        predicted = forecast(pages)
        total[predicted, truth] += 1
        seen[pages][truth] = key
        saved[tuple(packets[:5])][truth] = key
    assert total == {(3, 3): 662, (2, 2): 55, (2, 3): 3, (3, 2): 3, (None, 3): 7, (None, 2): 4}
    for groups in (seen, saved):
        assert len(groups) == 38 and sum(len(g) > 1 for g in groups.values()) == 2
    print(total)
    print(Counter(witnesses(data).values()))


# Selected after scoring. Each pair ties on a subset of source placements.
PAIRS = (
    ("19/2,37/2", "37/2"),
    ("2/1,34/0", "34/0"),
    ("1/0,6/1", "25/2,32/2"),
    ("4/2,26/2", "19/2,37/2"),
    ("1/0,21/1", "1/2,37/2"),
    ("19/2,37/2", "1/0,26/2"),
    ("4/2,30/2", "10/1,26/2"),
    ("4/2,34/2", "2/1,34/0"),
    ("1/0", "2/1,34/0"),
    ("4/2,35/2", "4/2,26/2"),
)


def history(row):
    """Trace possible even origins in the causal past of 0's fifth receipt."""
    sites = {int(k): v for k, v in row["sites"].items()}
    words = {u: deque(bytes.fromhex(r[3])) for u, r in sites.items()}
    supports = {u: 0 if u % 2 else 1 << (u//2) for u in words}
    incoming = defaultdict(deque)
    credit = Counter()
    events = []
    while credit[0] < 5:
        advanced = False
        for u, book in words.items():
            if not book:
                continue
            op = book[0] % 8
            v = sites[u][int(op >= 3)][op % 3]
            if op < 3:
                incoming[u, v].append((supports[u], credit[u]))
            else:
                if not incoming[v, u]:
                    continue
                label, j = incoming[v, u].popleft()
                credit[u] += 1
                prior = supports[u]
                supports[u] |= label
                events.append((u, credit[u], v, j, prior, supports[u], label))
            advanced = True
            book.popleft()
        assert advanced
    need = {0: 5}
    selected = []
    for event in reversed(events):
        u, i, v, j = event[:4]
        if i <= need.get(u, 0):
            selected.append(event)
            need[v] = max(need.get(v, 0), j)
    return list(reversed(selected))


def labels(events, selection):
    """Name labels by their sites. A page is sealed before missing pages copy."""
    pages = {}
    packets = []
    for u, i, v, j, before, after, incoming in events:
        held = pages.get((u, i-1), {})
        offered = pages.get((v, j), {})
        if u == 0:
            packets.append((selection & incoming, offered))
        merged = selection & after
        if merged != (selection & before) and merged.bit_count() == 2:
            held = held | {merged: (u, i)}
        pages[u, i] = offered | held if offered else held
    assert len(packets) == 5
    return packets


def witnesses(data):
    remaining = {sum(1 << u for u in sites) for sites in combinations(range(19), 5)}
    result = {}
    for index, pair in enumerate(PAIRS):
        readings = []
        for key in pair:
            row = data[key]
            packets, _, counts, _ = E["replay"](row)
            tape = bytes.fromhex(row["sites"]["0"][3])
            assert bytes(x % 8 for x in tape[:11]) == bytes.fromhex("0001050204000301050204")
            assert row["fronts"][0][:5] == [1, 1, 1, 4, 5]
            readings.append((counts[0][5], [(u, m, f) for u, _, _, m, f in packets[:5]]))
        assert readings[0][0] != readings[1][0] and readings[0][1] == readings[1][1]
        a, b = [history(data[key]) for key in pair]
        tied = {m for m in remaining if labels(a, m) == labels(b, m)}
        result.update(dict.fromkeys(tied, index))
        remaining -= tied
    assert not remaining and len(result) == 11628
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
