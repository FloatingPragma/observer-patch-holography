"""Hold a cap against the complete screen it is a part of.

    python -m model.candidate_laws.hinge.cap_check 6 --rule hinge

On a complete screen of Level L this takes the cap of 2^L - 1 rings around
corner 11 and checks, with the screen's own opening copied onto the cap:

1. the tree depth of every corner of the screen is the deepest depth minus
   its hops to corner 11,
2. every cap corner's parent in the screen's tree is the one `Cap.parent`
   names,
3. the cap, repaired on its own, has the signs and counts the complete
   screen has there after its whole repair, and the same reversed sides,
4. the integer receipts of the homes at the centre of the cap equal those of
   the complete screen in every round the cap determines.

Every comparison is exact. A cap that passes is the complete screen's own
record on its domain.
"""

import argparse
import json
import tempfile
import time

import numpy as np

from . import law
from .cap import Cap, wave
from .records import read_words
from .run import targets
from .screen import Screen


def corner_hops(screen, source):
    a, b = screen.corner_links()
    first = np.searchsorted(a, np.arange(screen.n_corners + 1))
    d = np.full(screen.n_corners, -1, dtype=np.int64)
    d[source] = 0
    front = np.array([source])
    r = 0
    while len(front):
        r += 1
        nxt = np.unique(np.concatenate([b[first[c] : first[c + 1]] for c in front.tolist()]))
        nxt = nxt[d[nxt] < 0]
        d[nxt] = r
        front = nxt
    return d


def place(screen, cap, centre):
    """The screen's corner for every cap corner, found by walking the screen's own lattice."""
    following = {}
    for c0, c1, c2 in screen.homes.tolist():
        following[(c0, c1)] = c2
        following[(c1, c2)] = c0
        following[(c2, c0)] = c1

    def turn(c, back, k):
        for _ in range(k):
            back = following[(c, back)]
        return back

    K = cap.rings
    first = min(v for (c, v) in following if c == centre)
    ring1 = [first]
    for _ in range(4):
        ring1.append(following[(centre, ring1[-1])])
    axes = []
    for s in range(5):
        chain = [centre, ring1[s]]
        while len(chain) <= K:
            chain.append(turn(chain[-1], chain[-2], 3))  # straight on through a six-home corner
        axes.append(chain)
    on_screen = np.full(cap.n_corners, -1, dtype=np.int64)
    on_screen[0] = centre
    for s in range(5):
        t = (s + 1) % 5
        k = next(k for k in range(1, 6) if turn(axes[s][1], centre, k) == axes[t][1])
        for i in range(1, K + 1):
            step, back = turn(axes[s][i], axes[s][i - 1], k), axes[s][i]
            on_screen[int(Cap.corner(i, s * i))] = axes[s][i]
            for j in range(1, i):
                on_screen[int(Cap.corner(i, s * i + j))] = step
                step, back = turn(step, back, 3), step
            assert step == axes[t][i]
    assert np.all(on_screen >= 0) and len(np.unique(on_screen)) == cap.n_corners
    return on_screen


def check(level, rule, seed=321):
    clock = time.time()
    screen = Screen(level)
    cap = Cap(2**level - 1)
    parent, order = law.tree(screen)
    depth = np.empty(screen.n_corners, dtype=np.int64)
    for d, layer in enumerate(order):
        depth[layer] = d
    centre = int(np.argmax(depth))
    assert centre == 11 and screen.ring_size[centre] == 5
    hops = corner_hops(screen, centre)
    assert np.array_equal(depth + hops, np.full(screen.n_corners, depth.max()))  # 1
    on_screen = place(screen, cap, centre)
    assert np.array_equal(hops[on_screen], cap.ring_of)
    n = cap.inner_corners
    assert np.array_equal(parent[on_screen[:n]], on_screen[cap.parent()[:n]])  # 2
    # The screen's entry for every cap entry: the side that runs between the same two corners.
    start = on_screen[cap.homes].ravel()
    end = on_screen[np.roll(cap.homes, -1, axis=1)].ravel()
    h, k = screen.slot(start, end)
    entry = 3 * h + k
    assert np.array_equal((entry // 3).reshape(-1, 3), np.repeat((entry // 3).reshape(-1, 3)[:, :1], 3, axis=1))
    home_on_screen = (entry // 3).reshape(-1, 3)[:, 0]
    target = targets(screen, rule)
    assert np.array_equal(target[on_screen], cap.target(rule))
    first = law.opening(screen, seed)
    whole_signs, (wh, wk), whole_counts = law.settle_one_by_one(screen, first, target)
    cap_first = first.ravel()[entry].reshape(-1, 3)
    signs, (ch, ck), counts = cap.settle(cap_first, cap.target(rule))
    assert np.array_equal(signs.ravel(), whole_signs.ravel()[entry])  # 3
    assert np.array_equal(counts, whole_counts[home_on_screen])
    written_in_cap = entry[3 * ch + ck]
    written_on_screen = 3 * wh + wk
    inside = np.isin(written_on_screen, entry)
    twin_of = (3 * screen.across + screen.back).ravel()
    assert set(written_in_cap.tolist()) == set(written_on_screen[inside].tolist())
    # Every reversal of the whole repair that touches a cap side was made by a cap corner, and those come first.
    touches = np.isin(written_on_screen, entry) | np.isin(twin_of[written_on_screen], entry)
    assert np.array_equal(touches, inside) and np.all(np.nonzero(inside)[0] == np.arange(inside.sum()))
    # 4: receipts at the centre for every round the cap determines.
    group = cap.around(0, 2)
    rounds = 2 * cap.rings - 12
    with tempfile.TemporaryDirectory() as folder:
        wave(cap, signs, counts, group, rounds, folder)
        kept = read_words(folder)
    arrives_at, sign = law.wiring(screen, whole_signs)
    words = [int(q) for q in whole_counts.tolist() for _ in range(3)]
    where = entry.reshape(-1, 3)[group].ravel().tolist()
    for t in range(rounds + 1):
        assert [words[e] for e in where] == [int(x) for x in kept[t].ravel()], f"receipts of round {t}"
        if t < rounds:
            words = law.step_one_by_one(arrives_at, sign, words)
    return dict(level=level, rule=rule, seed=seed, cap_rings=cap.rings, cap_homes=cap.n_homes, screen_homes=screen.n_homes,
                depth_rule_holds_on_all_corners=screen.n_corners, parents_compared=int(n), signs_compared=int(signs.size),
                counts_compared=int(len(counts)), reversed_sides_in_cap=int(len(ch)), centre_homes=int(len(group)),
                rounds_compared=rounds, integers_compared=int(3 * len(group) * (rounds + 1)), identical=True,
                seconds=round(time.time() - clock, 1))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("levels", type=int, nargs="+")
    p.add_argument("--rule", default="hinge", choices=("hinge", "flat"))
    p.add_argument("--seed", type=int, default=321)
    a = p.parse_args()
    for level in a.levels:
        print(json.dumps(check(level, a.rule, a.seed)), flush=True)
