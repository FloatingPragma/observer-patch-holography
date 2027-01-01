"""Two balanced preparations. No records are read to choose their order."""

from collections import Counter
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = (HERE.parents[5] / "particle_identification/joint/field_probe_x"
         / "reversible_command/continuation/lattice/same_clock")
R = run_path(str(CLOCK / "replay.py"))
A = "NN WW NW WW WN NW WW WN NW NN WN WW NW NN WW NN WW NN WN WW WW WW".split()
B = "NN WN WN WN WN WN NW WN NW WN NN NW NW WN NW WN NW NW NW NW".split()
WORDS = tuple(x + y for x, y in product("NWPZ", repeat=2))
START = (R["BEGIN"], "NN")
ROOT = ((0, 0, 0, 2), "NN")


def advance(s, pair):
    def apply(t, word):
        for letter in word:
            t = R["S"]["step"](t, letter)[0]
        return t

    mid = apply(s, "".join(u + "NNNNNN" for u in pair + pair[1]))
    end, = (t for r in R["ADJUST"] if (t := apply(mid, r)) in R["CUTS"])
    return end


def preparations():
    """Consume a fixed prefix plus both circuits, then exhaust the unused arcs."""
    prefix = ["NN", "PN"]
    target = Counter({edge: 2 for edge in product(R["CUTS"], WORDS, WORDS)})
    move = {v: advance(*v) for v in product(R["CUTS"], WORDS)}
    unused = target.copy()
    for (state, entry), circuit in [(START, prefix), (ROOT, A), (ROOT, B)]:
        assert circuit[0] == entry
        for w, nxt in pairwise(circuit + [ROOT[1]]):
            unused[state, w, nxt] -= 1
            assert unused[state, w, nxt] >= 0
            state = move[state, w]
        assert state == ROOT[0]
    choices = {v: [x for x in reversed(WORDS) for _ in range(unused[*v, x])]
               for v in move}
    stack, rev = [ROOT], []
    while stack:
        v = stack[-1]
        if choices[v]:
            stack.append((move[v], choices[v].pop()))
        else:
            rev.append(stack.pop())
    assert rev[0] == START and rev[-1] == ROOT and not any(choices.values())
    tail = [w for _, w in reversed(rev)]
    output = {"AB": prefix + A + B + tail, "BA": prefix + B + A + tail}
    for pairs in output.values():
        state, used = START[0], Counter()
        for w, nxt in pairwise(pairs):
            used[state, w, nxt] += 1
            state = move[state, w]
        assert used == target and (state, pairs[-1]) == START
    return output


if __name__ == "__main__":
    for name, commands in preparations().items():
        print(name, len(commands), "commands")
