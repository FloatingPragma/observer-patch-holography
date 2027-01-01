"""Which readers can identify a changed order from passive marks?"""

from collections import defaultdict, deque
from pathlib import Path
from runpy import run_path
import numpy as np

HERE = Path(__file__).resolve().parent.parent
D = run_path(str(HERE / "two_bits.py"))
load = D["load"]


def releases():
    orig = load(
        "shift", "5290a9c99ef85759bd6b7f733a8d7ed44e7c7f1a2bdb39bbc88d39b71e7f8eeb"
    )
    public = load(
        "payee", "b0bf49f02eacf2e01f029cbb91e00846afbbd5c3d9a2dce2c3944d6a29522bb8"
    )
    third = load(
        "third", "e8725abb128d55091edd7c72c37ad9ee2bdd6bfed4571e5c4d528e7db56ca9dc"
    )
    for (sites, q, g, c, runs), ((f, u), marks), other in zip(
        orig, public, third, strict=True
    ):
        chart = {int(k): v for k, v in c.items()}
        leaf = chart[f][0].index(sites[6])
        v = chart[f][0][(leaf + 1) % 3]
        words = [
            {int(i): bytes.fromhex(w) for i, w in run["words"].items()}
            for run in [*runs, other]
        ]
        yield f, u, v, chart, words, marks + [other["marks"]]


def reach(words, chart):
    ids = {i: k for k, i in enumerate(sorted(words))}
    assert all(w and max(w) <= 5 for w in words.values())
    marks = {
        i: np.empty((sum(op >= 3 for op in w), len(ids)), dtype=np.int32)
        for i, w in words.items()
    }
    seen = {i: np.zeros(len(ids), dtype=np.int32) for i in words}
    inbox = defaultdict(deque)
    pos = dict.fromkeys(words, 0)
    queue = deque(words)
    active = set(queue)
    while queue:
        i = queue.popleft()
        active.remove(i)
        w = words[i]
        x = seen[i]
        k = ids[i]
        while pos[i] < len(w):
            op = w[pos[i]]
            if op < 3:
                j = chart[i][0][op]
                if j >= 0:
                    inbox[i, j].append(x.copy())
                    if j not in active:
                        active.add(j)
                        queue.append(j)
            else:
                j = chart[i][1][op - 3]
                if not inbox[j, i]:
                    break
                m = inbox[j, i].popleft()
                np.maximum(x, m, out=x)
                x[k] += 1
                marks[i][x[k] - 1] = x
            pos[i] += 1
    assert all(
        pos[i] == len(words[i]) and seen[i][k] == len(marks[i]) for i, k in ids.items()
    )
    assert not any(inbox.values())
    return ids, marks


def check():
    """Enumerate local door words and registered foreign receipt marks only."""
    for f, u, v, chart, words, real in releases():
        data = []
        for w, pages in zip(words, real, strict=True):
            ids, t = reach(w, chart)
            assert (
                t[f][:, ids[u]].tolist() == pages[0]
                and t[u][:, ids[f]].tolist() == pages[1]
            )
            data.append(t)
        # Each column is a separate passive registration. Compare at one receiver.
        assert min(ids) > 0
        assert {i for i in ids if words[0][i] != words[1][i]} == {u, f}
        assert {i for i in ids if words[1][i] != words[2][i]} == {v, f}
        complete = []
        tested = 0
        for i in ids:
            tests = []
            for a, b in ((0, 1), (1, 2), (0, 2)):
                diff = np.any(data[a][i] != data[b][i], axis=0)
                if i == u and a == 1:
                    assert np.flatnonzero(diff).tolist() == [ids[v]]
                if i == v and b == 1:
                    assert np.flatnonzero(diff).tolist() == [ids[u]]
                tests.append(diff | (words[a][i] != words[b][i]))
            if i in (u, v, f):
                continue
            for j in ids:
                if (i ^ j) & 1:
                    tested += 1
                    if all(row[ids[j]] for row in tests):
                        complete.append((i, j))
        if f == 663005:
            expected = [(662829, 663006), (662999, 663006), (663001, 662994)]
            assert tested == 13529
        else:
            expected = [
                (1727653, 1728332),
                (1727679, 1728332),
                (1728322, 1727667),
                (1728335, 1727676),
                (1728345, 1727676),
                (1728349, 1727676),
            ]
            assert tested == 13359
        assert complete == expected
        print(f, len(complete), "of", tested, complete)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
