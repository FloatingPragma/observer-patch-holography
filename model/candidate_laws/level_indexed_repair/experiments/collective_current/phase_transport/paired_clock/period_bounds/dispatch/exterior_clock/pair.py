"""When W and one other leaf have both finished, recover their paid cuts."""

from collections import deque
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "read.py"))
W, P, Z = D["LEAVES"]
EMPTY = ((b"", b""), (b"", b""))


@cache
def options(start, other):
    indices = (1, {P: 2, Z: 3}[other])
    rows = []
    for pair in product("NWPZ", repeat=2):
        end, words, cut, _ = D["transition"](start, "".join(pair))
        last = tuple(1 + words[i].rindex(D["FIRST_DOOR"][i], 0, cut[i]) for i in indices)
        rows.append((end, tuple(words[i] for i in indices), last))
    return rows


def prove(other):
    """Compare two arbitrary histories, retaining only unmatched suffixes."""
    initial = (D["BEGIN"], D["BEGIN"], EMPTY, False)
    todo = deque([initial])
    graph = {initial: set()}
    while todo:
        state = todo.popleft()
        a, b, tails, wrong = state
        for left, right in product(options(a, other), options(b, other)):
            x, words, p = left
            y, more, q = right
            pending = []
            different = wrong
            for i, (u, v) in enumerate(tails):
                first, second = u + words[i], v + more[i]
                if not (first.startswith(second) or second.startswith(first)):
                    break
                n = min(len(first), len(second))
                pending.append((first[n:], second[n:]))
                different |= len(u) + p[i] != len(v) + q[i]
            else:
                nxt = (x, y, tuple(pending), different)
                assert not (different and nxt[2] == EMPTY)
                assert max(len(w) for pair in pending for w in pair) <= 6 < min(map(len, words + more))
                graph[state].add(nxt)
                if nxt not in graph:
                    graph[nxt] = set()
                    todo.append(nxt)
    # Some different cuts can stay compatible with arbitrarily long prefixes.
    live = {s for s in graph if s[-1]}
    while (following := {s for s in live if graph[s] & live}) != live:
        live = following
    assert len(live) == 8
    return len(graph)


def decode(words, other=P):
    """Return the one-based last paid positions at each cut from two complete books."""
    left, right = (bytes.fromhex(w) if isinstance(w, str) else bytes(w) for w in words)
    opening = D["OPENING"][1]
    if not left.startswith(opening):
        raise ValueError("Incomplete W commissioning")
    active = {(D["BEGIN"], len(opening), 0): None}
    while active:
        new = {}
        for (state, i, j), path in active.items():
            if (i, j) == (len(left), len(right)):
                cuts = []
                while path:
                    path, cut = path
                    cuts.append(cut)
                return cuts[::-1]
            for end, (a, b), (u, v) in options(state, other):
                if left.startswith(a, i) and right.startswith(b, j):
                    new[end, i + len(a), j + len(b)] = (path, (i + u, j + v))
        active = new
    raise ValueError("No complete history matches this pair")


def check():
    from gzip import decompress
    from hashlib import sha256
    import json

    archive = run_path(str(HERE / "check.py"))
    raw = decompress((archive["ARCHIVE"] / "later.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == archive["DIGESTS"]["later"]
    data = json.loads(raw)
    for other, states, key in ((P, 59, "p_past"), (Z, 47, "z_past")):
        assert prove(other) == states
        for mount in ("5/1", "6/-1"):
            books = data[mount]["words"]
            cuts = decode((books[str(W)], books[str(other)]), other)
            full = D["decode"](books)
            assert len(cuts) == 2305 and cuts == [(r["w_past"], r[key]) for r in full]
        print(other, states, "states, 2305 paid cuts on each mounting")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
