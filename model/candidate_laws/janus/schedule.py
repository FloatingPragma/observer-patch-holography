"""Test the boundary between rearranging ready work and reversing causality."""

from itertools import permutations
import json

from .law import HERE, network, opening, service


def execute(h, level, p, jobs, order):
    pages = {}
    for k in order:
        visitor, q, u = jobs[k]
        receipt = service(level, h, visitor, p, q, u)
        pages[visitor] = receipt
        p = network.pole(q, receipt.w)
        assert network.side(p, u) == receipt.x
    return pages


def audit():
    data = json.loads((HERE / "records/results.json").read_text())
    for case in data["runs"]:
        n = case["homes"]
        level = 0 if n == 20 else 1
        s = network.levels()[level][0]
        start = opening(n, case["seed"])
        ordinary = tuple(range(3))
        changed = 0
        for h, (p, slots) in enumerate(start):
            jobs = [
                (int(j), q, u) for j, (q, u) in zip(s.across[h], slots, strict=True)
            ]
            actual = execute(h, level, p, jobs, ordinary)
            assert actual == {
                j: (x, q, y, w) for a, j, x, q, y, w in case["pages"] if a == h
            }
            for perm in permutations(ordinary):
                if perm != ordinary:
                    changed += execute(h, level, p, jobs, perm) != actual
        print(
            n,
            case["seed"],
            "changed contact pages under reordered local questions:",
            changed,
            "of",
            5 * n,
        )
    # Keep each address, question and private draw fixed. Change only the
    # dependency order for two replies by home 0 on the 20-home sphere.
    assert network.levels()[0][0].across[0].tolist()[:2] == [1, 5]
    jobs = [(1, 0, 0), (5, 1, 8)]
    a = execute(0, 0, 0, jobs, (0, 1))
    b = execute(0, 0, 0, jobs, (1, 0))
    assert (a[1].w, a[5].w) == (1, -1) and (b[1].w, b[5].w) == (-1, -1)
    print("Home 0 serves 1 then 5:", a)
    print("Home 0 serves 5 then 1:", b)


if __name__ == "__main__":
    audit()
