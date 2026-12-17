"""A prospective rank-three terminal distribution from the central sharp inputs."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ... import dynamics
from ..world import lens_archive as a

PATH = (785, 1106, 1118, 1119)
WALL = (787, 796, 1107, 1113, 1117)
DATA = Path(__file__).with_suffix(".json")


def registration():
    raw = DATA.read_bytes()
    assert sha256(raw).hexdigest() == (
        "d24d84cf4c3f8f19706fe77e5acffe169350b8871256cf06c3b672266c020fea"
    )
    data = json.loads(raw)
    assert data["manifest"] == a.stream.PIN and data["join"] == a.assess.HASH
    rows = a.records()
    rows.update({r[0]: r for r in data["rows"]})
    return rows


def preceding(rows):
    """All offers at the nine homes, including their complete causal past."""
    done = set()

    def include(d, i, j):
        x, y = sorted((i, j))
        if (d, x, y) in done:
            return
        assert d == a.links(rows[x])[y] == a.links(rows[y])[x] > 0
        done.add((d, x, y))
        for v in (x, y):
            for w, t in a.links(rows[v]).items():
                if 0 < t < d:
                    include(t, v, w)

    for h in PATH + WALL:
        for v, t in a.links(rows[h]).items():
            if t:
                include(t, h, v)
    return sorted(done)


def acceptance(rows):
    """Exact all-start weight, pruning only failed guards and expired loads."""
    initial = {h: bytes.fromhex(row[3])[0] for h, row in rows.items()}
    edges = preceding(rows)
    last = {z: d for d, i, j in edges for z in (i, j)}
    table = {(): 1}
    for d, x, y in edges:
        after = Counter()
        for items, weight in table.items():
            live = dict(items)
            p, q = live.pop(x, initial[x]), live.pop(y, initial[y])
            if (x, y) == (1106, 1118) and (p, q) != (1, 1):
                continue
            for bit in (0, 1):
                word = live.copy()
                left = (p + q + bit) // 2
                for z, load in ((x, left), (y, p + q - left)):
                    if d < last[z]:
                        word[z] = load
                    elif z in PATH + WALL and load != 1 + (z in WALL):
                        break
                else:
                    after[tuple(sorted(word.items()))] += weight
        table = after
    return Fraction(table[()], 1 << len(edges))


def release(left=1, right=2):
    """Fresh accepted copy. Compare an unread bit only at 785 after list one."""
    labels = dict(zip(PATH, (left, 5, 4, right), strict=True))
    s = dynamics.Sector(list(pairwise(PATH)), labels, [0, 0, 0])
    assert s.layers == ((0,), (1,), (2,))
    u = np.eye(len(s.words))
    for layer in s.layers:
        u = expm(-1j * s._generator(layer)) @ u
    project = np.array([[w[i] == 5 for w in s.words] for i in range(4)])
    first = u @ s.launch()
    following = project @ abs(u @ first) ** 2
    copied = sum(
        project @ abs(u @ (first * flag)) ** 2 for flag in (project[0], ~project[0])
    )
    return project @ abs(first) ** 2, following, copied


if __name__ == "__main__":
    print("acceptance", acceptance(registration()))
    print("first, second, copied", *release())
