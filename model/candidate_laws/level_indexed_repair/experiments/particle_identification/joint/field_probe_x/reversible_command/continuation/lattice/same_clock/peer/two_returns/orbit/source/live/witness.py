"""Replay original and substituted clock marks using only matched local histories."""

from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
POOL = run_path(str(HERE / "pooled.py"))
L = POOL["L"]


def delivered(words, chart, watch):
    """Queue issues in door order. A receipt learns the other clock by causal paths."""
    messages = defaultdict(deque)
    index = dict.fromkeys(words, 0)
    seen = dict.fromkeys(words, (0, 0))
    marks = [[], []]
    todo = deque(words)
    active = set(todo)
    while todo:
        u = todo.popleft()
        active.remove(u)
        while index[u] < len(words[u]):
            op = words[u][index[u]]
            if op < 3:
                v = chart[u][0][op]
                if v >= 0:
                    messages[u, v].append(seen[u])
                    if v not in active:
                        todo.append(v)
                        active.add(v)
            else:
                v = chart[u][1][op - 3]
                if not messages[v, u]:
                    break
                a, b = messages[v, u].popleft()
                x, y = seen[u]
                x, y = max(x, a), max(y, b)
                if u == watch[0]:
                    x += 1
                    marks[0].append(y)
                if u == watch[1]:
                    y += 1
                    marks[1].append(x)
                seen[u] = (x, y)
            index[u] += 1
    assert all(index[u] == len(w) for u, w in words.items())
    assert not any(messages.values())
    return marks


def load(name, digest):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def check():
    originals = load(
        "shift", "5290a9c99ef85759bd6b7f733a8d7ed44e7c7f1a2bdb39bbc88d39b71e7f8eeb"
    )
    relays = load(
        "relay", "e5235b94c9edd9bf83df93bfa9ff84c702bcdd46a02b2e2fdf23bb48bff8ae98"
    )
    for (sites, q, g, c, runs), (watch, stamps) in zip(originals, relays, strict=True):
        p, h, d, _, _, f, y = sites
        chart = {int(k): v for k, v in c.items()}
        leaf = chart[f][0].index(y)
        u = chart[f][0][(leaf + 2) % 3]
        assert chart[f][0][(leaf + 1) % 3] == watch[1]
        books = []
        aligned = []
        for late, (run, pages) in enumerate(zip(runs, stamps, strict=True)):
            words = {int(k): bytes.fromhex(w) for k, w in run["words"].items()}
            books.append(words)
            assert run["loss"] == 803
            assert delivered(words, chart, (y, h)) == run["marks"]
            assert delivered(words, chart, watch) == pages
            pairs = tuple(L["payments"](words[f], leaf))[:104]
            assert pairs == L["project"](
                leaf, chart[y][0].index(f), q, 0, 0, 0, g + late
            )
            assert POOL["compare"](pairs) == (6, 1, 4)
            both = L["SRC"]["ORBIT"]["payees"](run["words"], chart, sites)
            assert pairs == tuple((a, b) if p == u else (b, a) for a, b in both)
            # W and F are on the same lane. This is a path test only.
            target = 75 if q else 140
            assert pages[0][target - 1] - pages[0][target - 2] == 2 * (1 - late)
            W_at_F = delivered(words, chart, (watch[0], f))[1]
            groups = [
                len(list(ops))
                for inc, ops in groupby(words[f], lambda x: x >= 3)
                if inc
            ]
            assert [W_at_F[sum(groups[:z])] for z in (g + 2, g + 3)] == (
                [73, 76] if q else [139, 144]
            )
            dates = list(L["dates"](pairs))
            t, j, bit = L["opportunity"](dates)
            assert (t, j, bit) == (g + 2, g, not late)
            assert dates[j - 37 + 1][2] == (6 if late else 7)
            aligned.append(
                (tuple(x for x, _ in pairs[:j]), tuple(x for _, x in pairs[:t]))
            )
            assert [int(x) for x, _ in pairs[g : g + 2]] == [1 - late, late]
            assert [int(x) for _, x in pairs[g : g + 2]] == [1, 1]
        a, b = books
        assert a.keys() == b.keys()
        assert {i for i in a if a[i] != b[i]} == {u, f}
        assert all(Counter(a[i]) == Counter(b[i]) for i in a)
        assert aligned[0] == aligned[1] and runs[0]["marks"] == runs[1]["marks"]
        target = 75 if q else 140
        values = [m[0][target - 1] for m in stamps]
        assert values == ([124, 122] if q else [142, 140])
        print(f, u, len(a) - 2, watch, target, values)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
