"""Verify a complete OR-ancestry certificate using only local ticket order."""

from collections import defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PROFILE = HERE.parents[5] / "families/face_returns/bounded_charge/profile.py"


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def main():
    assert __debug__
    proof = load(HERE / "books.json.gz")
    names, rows, _, _ = run_path(str(PROFILE))["study"]()
    working = set(rows)
    root = proof["root"]
    assert root == 1582 and len(working) == 6426
    inward, outward = proof["inward"], proof["outward"]
    # Each ticket gives the shared occurrence on this directed edge, positive
    # payer and recipient entry ordinals, and the matching marked words.
    for u, v, n, paid, received, x, y in inward + outward:
        assert (
            min(n, paid, received) >= 1
            and x >> 3 == y >> 3
            and x % 8 < 3
            and 3 <= y % 8 < 6
        )
        assert rows[u][x % 8] == v and sorted(rows[v])[y % 8 - 3] == u
    successor = {e[0]: e for e in inward}
    assert len(successor) == len(inward) == 6425 and set(successor) == working - {root}
    inputs = defaultdict(list)
    for u, v, _, issued, received, _, _ in inward:
        inputs[v].append(received)
        if v != root:
            assert received < successor[v][3]
    # Every opening has a directed path into the same root; local arrival
    # precedes its next required send. Connectedness rules out a detached loop.
    reached = {root}
    for u in working:
        v = u
        chain = set()
        while v not in reached:
            assert v not in chain
            chain.add(v)
            v = successor[v][1]
        reached.update(chain)
    all_in = max(inputs[root])

    ancestors = {e[1]: e for e in outward}
    assert root not in ancestors and len(ancestors) == len(outward)
    ready = {root: all_in}
    for v in ancestors:
        chain = []
        u = v
        while u not in ready:
            assert u not in chain
            chain.append(u)
            u = ancestors[u][0]
        for child in reversed(chain):
            parent, _, _, issue, receive, _, _ = ancestors[child]
            assert ready[parent] < issue
            ready[child] = receive

    physical = {str(2 * h + k): 2 * i + k for i, h in enumerate(names) for k in (0, 1)}
    entry = load(HERE.parents[1] / "seeds202.json.gz")["1480"]
    walk = entry["lastWalk"]
    first = {}
    for sent, got, x, y, debit, credit in walk:
        first.setdefault(physical[sent], (1, debit, x))
        if got is not None:
            first.setdefault(physical[got], (0, credit, y))
    assert len(walk) == 1241 and len(first) == 495
    archived = {int(k): v for k, v in proof["firstTailEvent"].items()}
    assert set(archived) == set(first)
    for u, (kind, num, pos, word) in archived.items():
        assert (kind, num, word) == first[u] and ready[u] < pos and word >> 3 == 31

    route = proof["route"]
    assert len(route) == 18 and route[0][0] == 1582 and route[-1][:2] == [3249, 3432]
    assert route[0][2] == 806 and route[-1][3] == 1380
    path = [u for u, *_ in route] + [3432]
    assert 19 == len(set(path)) and path[0] == root
    panels = proof["panels"]
    for key, arm in panels.items():
        expected = 15 if key == "69/1" else 31
        assert len(arm["flight"]) == 18
        for item, (u, v, _, _) in zip(arm["flight"], route, strict=True):
            sent, prior, word, reply, a, b = item
            assert sent == prior == word >> 3 == reply >> 3 == expected
            assert rows[u][word % 8] == v and sorted(rows[v])[reply % 8 - 3] == u
            assert ready[u] < a and ready[v] < b
    on, off = panels["69/0"], panels["69/1"]
    assert on["sources"] == off["sources"] == [4554, 5070, 3532, 148, 3070]
    assert on["opening"] == [1, 2, 4, 8, 16] and off["opening"] == [1, 2, 4, 8, 0]
    for arm, mark in ((on, 16), (off, 0)):
        early = {int(u): list(bytes.fromhex(w)) for u, w in arm["early"].items()}
        assert all(len(early[u]) == 6 for u in (3070, 3249, 3432))
        send = next(w for w in early[3070] if w % 8 < 3 and rows[3070][w % 8] == 3249)
        r = early[3249][0]
        assert (
            r % 8 >= 3
            and sorted(rows[3249])[r % 8 - 3] == 3070
            and send >> 3 == r >> 3 == mark
        )
        send = next(w for w in early[3249] if w % 8 < 3 and rows[3249][w % 8] == 3432)
        words = early[3432]
        assert all(w % 8 < 3 and w >> 3 == 0 for w in words[:3])
        assert words[3] % 8 >= 3 and sorted(rows[3432])[words[3] % 8 - 3] == 3249
        assert send >> 3 == words[3] >> 3 == mark
    print(
        f"{len(inward)} convergence tickets, {len(outward)} distribution tickets; "
        f"all {len(working)} opening sources already at all {len(first)} visited stations."
    )
    print(
        "1,241 tail payments, 18 shortest-flight receivers already informed; "
        "placement 69 delivered a new fifth mark on 3432 receipt 1, none on receipt 1380."
    )


if __name__ == "__main__":
    main()
