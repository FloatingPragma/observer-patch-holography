"""Read successive N credit marks at W. The detector sees only their differences."""

from collections import defaultdict
from functools import cache
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().parents[1] / "replay.py"))
START = (2, 0, 2, 0)
WIDTH = 24


def arc(s, d, e, batch=False):
    """One legal interval. Translate its initial N mark to 2 on every arc."""
    step = R["S"]["step"]
    program = "".join(letter + "NNNNNN" for letter in (d, e, e))

    def end(grants):
        t = s
        for letter in grants:
            t = step(t, letter)[0]
        return t

    (reset,) = (r for r in R["ADJUST"] if end(program + r) in R["CUTS"])
    hands = list(s)
    payments = []
    for letter in program + reset:
        payer = "NWPZ".index(letter)
        while payer >= 0:
            k = hands[payer]
            hands[payer] = (k + 1) % 3
            payee = k + 1 if payer == 0 else (0 if k == 0 else -1)
            payments.append((payer, payee))
            payer = payee
    assert tuple(hands) == end(program + reset)
    if batch:
        assert (s, d, e) == (START, "W", "P")
        # Z→N, N→W, W→buyer, P→N, N→P, P→buyer. See BATCH.md.
        old = [(3, 0), (0, 1), (1, -1), (2, 0), (0, 2), (2, -1)]
        (index,) = (i for i in range(len(payments)) if payments[i : i + 6] == old)
        payments[index : index + 6] = [old[j] for j in (0, 3, 1, 4, 2, 5)]
    n = 2
    marks = []
    for u, v in payments:
        if v == 0:
            n += 1
        if v == 1:
            assert u == 0
            marks.append(n)
    assert n == 16
    return s, tuple(hands), tuple(marks)


@cache
def graph():
    arcs = [arc(s, d, e) for s, d, e in product(sorted(R["CUTS"]), "NWPZ", "NWPZ")]
    changed = arc(START, "W", "P", True)
    normal = arc(START, "W", "P")
    assert normal[:2] == changed[:2]
    (where,) = (
        i for i, (a, b) in enumerate(zip(normal[2], changed[2], strict=True)) if a != b
    )
    target = (len(arcs), where)
    arcs.append(changed)
    # Vertex (arc, index) is an incoming W mark. Edges carry differences.
    prior = defaultdict(list)
    for j, (_, t, marks) in enumerate(arcs):
        prior[t].append((j, len(marks) - 1))
    back = {}
    for j, (s, _, marks) in enumerate(arcs):
        back[j, 0] = [(marks[0] + 14 - arcs[k][2][i], (k, i)) for k, i in prior[s]]
        for i, (a, b) in enumerate(pairwise(marks), 1):
            back[j, i] = [(b - a, (j, i - 1))]
    return arcs, back, target


@cache
def patterns():
    _, back, target = graph()
    paths = {(target, ())}
    for _ in range(WIDTH - 1):
        paths = {(v, (x,) + word) for u, word in paths for x, v in back[u]}
    return frozenset(word for _, word in paths)


def flags(marks):
    """One-based indices of changed receipts, from the 24th delivered mark onward."""
    words = patterns()
    delta = tuple(b - a for a, b in pairwise(marks))
    return tuple(
        i + 1
        for i in range(WIDTH - 1, len(delta) + 1)
        if delta[i - WIDTH + 1 : i] in words
    )


def opening_flags(marks):
    """Optional first 23 marks only, given the known commissioning cut."""
    prefix = (0, 1, 2, 0, 2, 1, 1, 1, 1, 1, 1, 1, 2, 0, 1, 2, 1, 0, 3)
    return (20,) if tuple(b - a for a, b in pairwise(marks[:20])) == prefix else ()


def proof():
    """Number of backward vertex pairs still tied at each suffix length."""
    arcs, back, target = graph()
    assert len(arcs) == 145 and len(back) == 1757 and len(patterns()) == 49
    # Backward matches extend to admissible trials from the actual opening.
    assert {t for s, t, _ in arcs if s == R["BEGIN"]} == R["CUTS"]
    pairs = {(target, v) for v in back if v != target}
    counts = []
    for _ in range(WIDTH):
        counts.append(len(pairs))
        pairs = {
            (u, v) for a, b in pairs for x, u in back[a] for y, v in back[b] if x == y
        }
    assert counts[-2:] == [25, 0]
    # The same 23 marks up to an additive shift can signal a batch or an ordinary event.
    tied = set(back)
    word = (1,) * 15 + (2, 0, 1, 2, 1, 0, 3)
    for x in word:
        tied = {
            u
            for u, edges in back.items()
            if any(k == x and v in tied for k, v in edges)
        }
    assert target in tied and len(tied) > 1

    # The third command cannot contain a target among the first 23 marks.
    assert min(len(a) for _, _, a in arcs) == 11 and target[1] == 6
    for s, t, a in arcs:
        if s != R["BEGIN"]:
            continue
        for j, (x, _, b) in enumerate(arcs):
            if t == x:
                marks = a + tuple(14 + v for v in b)
                assert opening_flags(marks) == ((20,) if j == target[0] else ())
                if j == target[0]:
                    assert len(a) + target[1] + 1 == 20

    # Control using the supplied absolute phase in the 14-receipt laboratory.
    ends = [m[: i + 1] for _, _, m in arcs[:-1] for i, x in enumerate(m) if x == 11]
    assert len(ends) == 151 and min(map(len, ends)) == 7
    assert sum(m[-3:] == (8, 8, 11) for m in ends) == 12
    assert not any(m[-4:] == (7, 8, 8, 11) for m in ends)
    _, t, m = arcs[target[0]]
    assert m[target[1] - 3 :] == (7, 8, 8, 11, 11, 11, 14, 15)
    choices = [a[0] + 14 - 11 for s, _, a in arcs if s == t]
    assert choices.count(5) == 4 and choices.count(6) == 12 and len(choices) == 16
    return tuple(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Surviving pairs at each suffix length", proof())
