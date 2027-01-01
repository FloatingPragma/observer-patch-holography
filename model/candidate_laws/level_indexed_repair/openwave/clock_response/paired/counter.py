"""Read two local stopping positions in the repeated-grant archive."""
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

LAW = Path(__file__).resolve().parents[3]
REPEAT = LAW / ("experiments/particle_identification/joint/field_probe_x/reversible_command/"
                "continuation/lattice/same_clock/peer/two_returns/orbit/source/turn/mark_bill/"
                "transfer/fixed/leaf/repeat")
CYCLE = run_path(str(REPEAT.parents[4] / "wheel.py"))["cycle"]
DIGEST = "1c9ec44dd7aa9d5d0d9a85909e11d37e2bd00abb905fc5501b4a708c1256e295"


def readings(chart, sites, run):
    """Pair the nth P→H issue and receipt and the nth H→P issue and receipt."""
    p, h, _, _, _, f, _ = sites

    def blocks(home):
        raw = bytes.fromhex(run["words"][str(home)])
        return (list(group) for _, group in groupby(raw, lambda op: op >= 3))

    left, right = blocks(p), blocks(h)
    b, m = [None], [0]
    received = 0
    for t in range(1, 81):
        outgoing, returns = next(left), next(left)
        inbox, replies = next(right), next(right)
        expected = [0, 1, 2] if t <= 49 else [1, 2, 0]
        assert outgoing == ([0] + expected if t == 50 else expected)
        assert replies == [0, 1, 2]
        assert all(v >= 3 for v in returns + inbox)
        assert sum(chart[p][0][v] == h for v in outgoing) == 1
        assert sum(chart[h][0][v] == p for v in replies) == 1
        assert returns.count(3 + chart[p][1].index(h)) == 1
        slot = 3 + chart[h][1].index(p)
        assert inbox.count(slot) == 1
        b.append(int(3 + chart[p][1].index(f) in returns))
        m.append(run["marks"][1][received + inbox.index(slot)])
        received += len(inbox)
    return b, m


def wheel(step, y, g, j):
    state = (0, 0, 0, 0)
    leaf = middle = hub = 0
    b, m, states = [None], [0], [None]
    for t in range(1, 81):
        m.append(hub)
        state, (paid, back, out) = step(state)
        if back:
            middle = leaf
        if paid:
            hub = middle
        leaf += int(y in out)
        b.append(int(paid))
        state = (state[0] + g*(t == 8) + (t == 49), state[1] + j*(t == 48), *state[2:])
        states.append((*state, leaf, middle, hub))
    return b, m, states


def first_repeat(m, a):
    return next(t for t in range(50+a, len(m)) if m[t] == m[t-1])


def inspect(b, m, a, j):
    k, n, e = (j+1)//2, j//2, j % 2
    u, r = b.index(0, 49), first_repeat(m, a)
    assert (u, r) == (51+k, 50+a+n)
    assert [v-m[48] for v in m[49+a:r]] == list(range(3, 4+n))
    assert m[r+(2 if a == n == 0 else 1)] - m[r] == 2*e
    assert m[u]-m[48] == 3+k+e
    assert u+r-101-a == 3*(u-51)+3-(m[u]-m[48]) == j
    assert m[49+a+k]-m[48] == 3+k-e


def fixed(b, m, a, limit):
    cap = (limit+1)//2
    t = 50+cap
    left = b[49:t+1]
    k = left.index(0)-2 if 0 in left else cap
    party = m[49+a:t+1]
    n = next((i for i, (v, w) in enumerate(zip(party, party[1:])) if v == w), cap)
    # H supplies only the parity of n.
    return 2*k - ((k - (n % 2)) % 2)


def same_future(step, x, y):
    # After the fixed command no further perturbation occurs in this comparison.
    seen = set()
    while (x, y) not in seen:
        seen.add((x, y))
        x, left = step(x)
        y, right = step(y)
        assert left[0] == right[0]
    return len(seen)


def check(lab, a):
    p, h, d, s, x, f, y = sites = lab["sites"]
    g = 1 + 2*a
    chart = {int(u): row for u, row in lab["chart"].items()}
    assert (p, h) == ((662994, 662999), (1728332, 1728345))[a]
    assert chart[p][0][0] == f and chart[h][0][0] == p
    assert set(chart[f][1]) == {p, d, y} and set(chart[f][0]) == {p, d, y}
    assert sorted(chart[y][1]) == [-1, -1, f] and sorted(chart[y][0]) == [-1, -1, f]
    assert set(chart[f][0]) & set(chart[h][1]) == {p}
    assert set(chart[p][1]) == {s, h, f}
    assert set(chart[s][1]) == {x, p, -1} and set(chart[x][1]) == {s, -1}
    step = CYCLE(chart, p, f, y, 2)[1]
    trial, states, words = {}, {}, {}
    assert len(lab["runs"]) == 28
    for key, run in lab["runs"].items():
        opening, j = map(int, key.split("/"))
        b, m = readings(chart, sites, run)
        bb, mm, q = wheel(step, y, opening, j)
        assert (b, m) == (bb, mm)
        assert b[45] == int(opening == g)
        if opening != g:
            assert opening == g+2 and j in (0, 1, 2)
            assert b.index(0, 49) != 51+(j+1)//2
            continue
        inspect(b, m, a, j)
        assert m[48] == 33+a
        trial[j], states[j] = (b, m), q
        words[j] = bytes.fromhex(run["words"][str(p)])
        if j >= 2:
            assert q[49][:4] == (1, j-1, 1-a, 0)
            assert tuple(v-m[48] for v in q[49][4:]) == (5-a, 4-a, 4-a)

    assert set(trial) == set(range(25))
    assert len(set(words.values())) == 13
    for j in range(1, 24, 2):
        assert words[j] == words[j+1]
    for j in (1, 3):
        assert same_future(step, states[j][49][:4], states[j+1][49][:4]) > 0
    for j in range(2, 23):
        before, after = states[j], states[j+2]
        assert all(after[t+1] == (*before[t][:4], *(v+1 for v in before[t][4:]))
                   for t in range(49, 80))
    for limit in range(1, 25):
        k = (limit+1)//2
        for j in range(limit+1):
            assert fixed(*trial[j], a, limit) == j
        assert all(left[:50+k] == right[:50+k] for left, right in zip(trial[2*k-2], trial[2*k-1]))
    for stop in (61+a, 62+a):
        classes = {tuple(m[48:stop+1]) for b, m in trial.values()}
        assert len(classes) == (24 if stop == 61+a else 25)
    print("P", p, "H", h, "13 P words, 25 joint by 62, 25 H by", 62+a, "3 controls")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = decompress((REPEAT / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    labs = json.loads(raw)
    assert len(labs) == 2
    for a, lab in enumerate(labs):
        check(lab, a)
