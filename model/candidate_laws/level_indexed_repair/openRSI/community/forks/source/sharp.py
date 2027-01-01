"""Sharp local memory for predicting the numbered paths of calls from 38 to 33."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent.parent
R = run_path(str(HERE / "read.py"))
X, D = R["X"], R["CONTACTS"]


def machine(full):
    """All legal last reports in the 33 subtree immediately after paying 38."""
    ids = (33, 0, 7, 96, 129, 64, 134) + ((1,) if full else ())
    turns, calls = {}, {}
    for tail in product(range(3), repeat=len(ids) - 1):
        state = (1,) + tail
        last = dict(zip(ids, state, strict=True))
        if any(D[v][last[v]] == u for u in ids if (v := D[u][last[u]]) in last):
            continue
        paths = []
        while True:
            u, path = 33, []
            while u in last:
                last[u] = (last[u] + 1) % 3
                path.append((u, last[u]))
                u = D[u][last[u]]
            paths.append(tuple(path))
            if u == 38:
                break
            assert u == X or (not full and u == 1)
        nxt = tuple(last.values())
        turns[state] = (nxt, len(paths), paths[0])
        for j, path in enumerate(paths):
            done = j + 1 == len(paths)
            calls[state, j] = ((nxt, 0) if done else (state, j + 1), int(done), path)
    for table, period in zip(
        (turns, calls), (1128, 2521) if full else (72, 161), strict=True
    ):
        assert len(table) == period * (1 if full else 6)
        assert set(t[0] for t in table.values()) == set(table)
        unseen = set(table)
        while unseen:
            start = s = next(iter(unseen))
            for _ in range(period):
                unseen.remove(s)
                s = table[s][0]
            assert s == start
    return turns, calls


def labels(table, k):
    previous = {v[0]: u for u, v in table.items()}
    result = {}
    for state in table:
        t = state
        word = []
        for _ in range(k):
            t = previous[t]
            word.append(table[t][1])
        result[state] = bytes(reversed(word))
    return result


def side_bit(paths):
    """Who answered first in the three most recent completed turns at 129?"""
    replies, turns = [], 0
    for path in paths:
        for u, door in reversed(path):
            if (u, door) == (129, 2):
                turns += 1
                if turns == 4:
                    assert sorted(replies) == [64, 134]
                    return int(replies[-1] == 64)
            if turns and u in (64, 134) and door == 2:
                replies.append(u)
    raise AssertionError("Need more history at 129")


def groups(table, histories, bits, trim=0):
    out = {}
    for s in table:
        key = (histories[s][trim:], bits[s])
        out.setdefault(key, []).append(s)
    return out


def conflict(table, classes):
    """Force different next paths even if collector door numbers are ignored."""
    return any(
        len({tuple(u for u, d in table[s][2]) for s in cell}) > 1
        for cell in classes.values()
    )


def audit(full):
    turns, calls = machine(full)
    prior = {v[0]: u for u, v in calls.items()}

    def history(t):
        while True:
            t = prior[t]
            yield calls[t][2]

    bits = {t: None if full else side_bit(history(t)) for t in calls}
    keys = []
    for table, k, period in (
        (turns, 58 if full else 23, 72),
        (calls, 131 if full else 52, 161),
    ):
        side = bits if table is calls else {s: bits[s, 0] for s in table}
        words = labels(table, k)
        lookup = groups(table, words, side)
        assert len(lookup) == len(table)
        assert conflict(table, groups(table, words, side, trim=1))
        if not full:
            none = dict.fromkeys(table)
            forever = groups(table, labels(table, period), none)
            assert conflict(table, forever)
            sizes = {1: 144, 2: 144} if table is turns else {1: 322, 2: 322}
            assert Counter(map(len, forever.values())) == sizes
            # k symbols recover every distinction the infinite past can make.
            assert len(groups(table, words, none)) == len(forever)
            assert len(groups(table, words, none, trim=1)) < len(forever)
        keys.append({k: v[0] for k, v in lookup.items()})
    return turns, calls, keys


def replay(row, machines):
    """Decode at receipt 301 from 33 and score all paths on the next 10,152 turns."""
    full = row["extended"]
    turns, calls, (gap_key, bit_key) = machines
    ids = row["sites"][:-4]
    tapes = dict(zip(ids, map(bytes.fromhex, row["words"]), strict=True))
    incoming = dict(zip(ids, row["incoming"][:-4], strict=True))
    doors = dict(zip(ids, row["doors"][:-4], strict=True))
    w = tapes[38]
    c = [i for i, x in enumerate(w[::2]) if x == 3 + incoming[38].index(33)]
    gaps = bytes((b - a) // 3 for a, b in pairwise(c))
    sent = [j for j, d in enumerate(w[1::2]) if d == D[38].index(33)]
    bits = bytes(
        w[2 * j + 2] == 3 + incoming[38].index(33) for j in sent if 2 * j + 2 < len(w)
    )
    assert all(j % 3 == sent[0] % 3 for j in sent)
    at = Counter()

    def read():
        prev, u = 38, 33
        path = []
        while u in tapes and u != 38:
            src, d = tapes[u][at[u] : at[u] + 2]
            assert src == 3 + incoming[u].index(prev)
            at[u] += 2
            path.append((u, d))
            prev, u = u, doors[u][d]
        return tuple(path)

    i = 300
    j = sent.index(c[i] - 1) + 1
    earlier = [read() for _ in range(j)]
    side = None if full else side_bit(reversed(earlier))
    state = gap_key[gaps[i - (58 if full else 23) : i], side], 0
    assert state == bit_key[bits[j - (131 if full else 52) : j], side]
    scores = Counter()
    last57, last130 = {}, {}
    for _ in range(sum(gaps[i : i + 10152])):
        nxt, bit, path = calls[state]
        if full:
            assert bit_key[bits[j - 131 : j], None] == state
            if bits[j - 1]:
                assert (gap_key[gaps[i - 58 : i], None], 0) == state
                # Keep all of 38's actual symbols between the two receipts.
                raw = w[2 * c[i - 57] : 2 * c[i] + 1]
                last57.setdefault(raw, {}).setdefault(tuple(u for u, d in path), i + 1)
                raw = w[2 * (c[i] - 389) : 2 * c[i] + 1]
                last130.setdefault(raw, {}).setdefault(tuple(u for u, d in path), i + 1)
        assert path == read() and bits[j] == bit
        scores["issues"] += len(path)
        scores["from1"] += path.count((1, 2))
        scores["calls"] += 1
        scores["replies"] += bit
        state, j, i = nxt, j + 1, i + bit
    assert scores["replies"] == 10152
    assert (scores["calls"], scores["issues"], scores["from1"]) == (
        (22689, 67068, 216) if full else (22701, 65988, 0)
    )
    if full:
        loss, back = (33, 0, 33, 96), (33, 0, 33, 96, 33)
        assert {back: 394, loss: 1986} in last57.values()
        assert {loss: 576, back: 2368} in last130.values()
    print("Extended", full, "reverse", row["reverse"], dict(scores))


def check():
    machines = {full: audit(full) for full in (True, False)}
    for pos, k in ((0, 66), (1, 149)):
        left, right = (set(labels(m[pos], k).values()) for m in machines.values())
        assert not (left & right)
        assert {w[1:] for w in left} & {w[1:] for w in right}
    raw = gzip.decompress((HERE / "doors.gz").read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    for row in json.loads(raw):
        replay(row, machines[row["extended"]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
