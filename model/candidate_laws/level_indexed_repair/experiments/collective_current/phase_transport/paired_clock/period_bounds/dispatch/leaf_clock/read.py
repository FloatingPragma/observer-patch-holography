"""Count complete N windows from W's operations alone. No N marks or breaks."""
from collections import defaultdict, deque
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE.parent / "exterior_clock/read.py"))
START, OPENING = D["BEGIN"], D["OPENING"][1]
CUTS = {s for s in product(range(3), repeat=4) if sum((0, 2, 1)[k] for k in s[1:]) == 1}
assert len(CUTS) == 9 and START in CUTS


def transitions(s):
    for d, e in product("NWPZ", repeat=2):
        end, words, position, _ = D["transition"](s, d + e)
        assert end in CUTS and sum(x >= 3 for x in words[0]) == 14
        w = words[1]
        yield end, w, 1 + w.rindex(0, 0, position[1])


def tokens(word):
    """One bit per W issue. Did W receive immediately before issuing?"""
    assert all(x in (0, 1, 2, 5) for x in word)
    assert all(i+1 < len(word) and word[i+1] < 3 for i, x in enumerate(word) if x == 5)
    return bytes(int(i > 0 and word[i-1] == 5) for i, x in enumerate(word) if x < 3)


@cache
def machine():
    """Each path emits one count at the end of each whole command."""
    edges = defaultdict(lambda: defaultdict(set))
    for start in CUTS:
        for end, w, _ in transitions(start):
            src = start
            bits = tokens(w)
            assert bits
            for i, bit in enumerate(bits, 1):
                last = i == len(bits)
                dst = end if last else (start, bits[:i])
                edges[src][bit].add((dst, int(last)))
                src = dst

    # Strip the common minimum count from every set of live parses.
    initial = frozenset([(START, 0)])
    index, queue = {initial: 0}, deque([initial])
    steps, finish = {}, {}
    while queue:
        bank = queue.popleft()
        state = index[bank]
        ends = {d for h, d in bank if h in CUTS}
        assert len(ends) <= 1
        if ends:
            finish[state] = ends.pop()
        for bit in (0, 1):
            paths = {(v, d+e) for h, d in bank for v, e in edges[h][bit]}
            if not paths:
                continue
            shift = min(n for _, n in paths)
            target = frozenset((v, n-shift) for v, n in paths)
            assert shift in (0, 1) and all(d in (0, 1) for _, d in target)
            if target not in index:
                index[target] = len(index)
                queue.append(target)
            steps[state, bit] = index[target], shift
    assert (len(index), len(steps), len(finish)) == (2111, 2601, 80)
    return steps, finish


def count(word):
    """The caller knows W has finished a whole number of commands."""
    assert word.startswith(OPENING)
    steps, finish = machine()
    state = base = 0
    for bit in tokens(word[len(OPENING):]):
        state, shift = steps[state, bit]
        base += shift
    return base + finish[state]


def last_issues(word):
    """Possible last W issues reaching each N cut, for a complete W book."""
    frontier = {(START, len(OPENING))}
    layers = []
    for _ in range(count(word)):
        layer = {((s, i), (t, i+len(w)), i+k) for s, i in frontier
                 for t, w, k in transitions(s) if word.startswith(w, i)}
        layers.append(layer)
        frontier = {end for _, end, _ in layer}
    live = {v for v in frontier if v[1] == len(word)}
    answers = []
    for layer in reversed(layers):
        answers.append({k for _, v, k in layer if v in live})
        live = {u for u, v, _ in layer if v in live}
    assert live == {(START, len(OPENING))}
    return answers[::-1]
