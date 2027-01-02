"""Predict 11's pilot gaps without any book with a direct contact to 11."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "pilot.py"))
D = P["D"]
V = range(38)
PANEL = tuple(u for u in range(32) if u != 11 and 11 not in D[u])
assert set(V) - set(PANEL) == {0, 11, 14, 18, 32, 33, 34, 35, 36, 37}
WIDTH = 18


def cut(pages):
    return {u: bytes.fromhex(pages[str(u)][: 2 * WIDTH]) for u in PANEL}


def answers(slots, prefix):
    """Enumerate all unseen first doors. Prune only on measured postings."""
    assert tuple(prefix) == PANEL
    start = [-1] * 38
    for u, w in prefix.items():
        assert len(w) == WIDTH
        start[u] = next(x - 248 for x in w if x < 251)

    def visit(side, hand, stock, pos, c0, c32, pilots, first):
        # An empty side before the first payment has no effect.
        while len(pilots) < 134:
            assert any(stock)
            unknown = [u for u in range(side, 38, 2) if stock[u] and hand[u] < 0]
            # Only branch when the hidden worker first makes a payment.
            if unknown:
                for choice in product(range(3), repeat=len(unknown)):
                    h, f = hand.copy(), first.copy()
                    for u, k in zip(unknown, choice, strict=True):
                        h[u] = f[u] = k
                    yield from visit(
                        side, h, stock.copy(), pos.copy(), c0, c32, pilots.copy(), f
                    )
                return
            incoming = [[] for _ in range(39)]
            for u in range(side, 38, 2):
                amount = min(stock[u], 3)
                if u == 1 or (u == 0 and c0 >= 2):
                    assert amount == 3
                stock[u] -= amount
                for _ in range(amount):
                    if u in prefix and pos[u] < WIDTH:
                        if prefix[u][pos[u]] != 248 + hand[u]:
                            return
                        pos[u] += 1
                    incoming[D[u][hand[u]]].append(u)
                    hand[u] = (hand[u] + 1) % 3
            # No direct contacts with 11 enter the comparisons with prefix.
            if 0 in incoming[11]:
                pilots.append((int(14 in incoming[11]), int(18 in incoming[11])))
            side = 1 - side
            for v in range(side, 38, 2):
                count = len(incoming[v])
                if not count:
                    continue
                stock[v] += count
                if v in prefix and pos[v] < WIDTH:
                    for j, u in enumerate(slots[v]):
                        if u in incoming[v] and pos[v] < WIDTH:
                            if prefix[v][pos[v]] != 251 + j:
                                return
                            pos[v] += 1
                if v == 0:
                    if c0 < 2 <= c0 + count:
                        stock[v] += 300
                    c0 += count
                elif v == 32:
                    if c32 < 54 <= c32 + count:
                        stock[v] += 2
                    c32 += count
        assert min(first) >= 0 and all(pos[u] == WIDTH for u in PANEL)
        a, b = zip(*pilots[126:133])
        yield tuple(first), (a, b, tuple(1 + x + y for x, y in pilots[126:133]))

    yield from visit(1, start, [0, 300] + [0] * 36, [0] * 38, 0, 0, [], start.copy())


def compare(slots, pages, *, changed=False):
    prefix = cut(pages)
    candidates = dict(answers(slots, prefix))
    assert len(set(candidates.values())) == 1
    prediction = next(iter(candidates.values()))
    differing = tuple(u for u in V if len({h[u] for h in candidates}) > 1)

    # Only after fixing the forecast, read the withheld book and trace ancestry.
    g = P["P"]["L"]["Books"](slots, pages)
    past = g.front(11, g.got[11][0][126], False)
    assert all(past[u] >= WIDTH for u in PANEL)
    target = P["measured"](g, 18)
    assert all((x != y) == changed for x, y in zip(prediction, target, strict=True))
    return (len(candidates), differing), target


def survey():
    seed = P["originals"]()
    totals = Counter()
    examples = {}
    for k in range(3):
        for p in combinations_with_replacement(V, k):
            pages = P["replay"](seed, p)
            group, result = compare(seed[0], pages)
            totals[group] += 1
            if p in ((), (34,)):
                examples[p] = cut(pages), result
            assert (group[0] == 2) == (p in ((1, 18), (15, 18)))
    assert totals == {(1, ()): 520, (3, (0,)): 258, (2, (11, 14)): 2}
    print("Earlier starts, possible completions and varying doors", totals)
    a, x = examples[()]
    b, y = examples[(34,)]
    assert x[2] == (3, 2, 2, 2, 2, 2, 2) and y[2] == (2, 2, 2, 2, 2, 2, 3)
    assert all(a[u][:5] == b[u][:5] for u in PANEL)
    assert [u for u in PANEL if a[u][5] != b[u][5]] == [23]
    assert D[23][a[23][5] - 248] == 12 and seed[0][23][b[23][5] - 251] == 34


def archive():
    raw = decompress((HERE / "pilot.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == P["RAW"]
    for (flip, cold, panel), expected in zip(
        json.loads(raw), (False, True), strict=True
    ):
        assert flip == expected
        slots, _, _ = P["P"]["X"]["initial"](1744, flip, cold)
        totals = Counter()
        refs = {}
        for (p, changed, _, _, pages), job in zip(panel, P["jobs"](), strict=True):
            prep = tuple(p)
            assert (prep, changed) == job
            group, _ = compare(slots, pages, changed=changed)
            if changed:
                assert refs[prep] == cut(pages)
            elif prep in P["BASES"][:2]:
                refs[prep] = cut(pages)
            else:
                totals[group] += 1
        assert totals == {(1, ()): 60, (3, (0,)): 16}
        print("Added starts, reversed priority", flip, totals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    archive()
    survey()
