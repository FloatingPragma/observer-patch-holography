"""Fit no times. Eliminate repeated directed delays on nearby resident books."""

from collections import Counter
from pathlib import Path
from runpy import run_path

D = run_path(str(Path(__file__).resolve().parent / "trials.py"))
P = D["P"]
add = P["add"]
B = {(131, 170): 1, (170, 131): 1}


def test(edges, k, x, y, area):
    basis = {}
    path, root = P["CLOSE"]["forest"](
        [(a, b) for a, b in edges if a[0] in area and b[0] in area], basis
    )

    def fixed(form, n):
        return not P["reduce_row"](add(form, B, -n), basis)

    def interval(u, i, j, n):
        a, b = (u, i), (u, j)
        return (
            a in path
            and b in path
            and root[a] == root[b]
            and fixed(add(path[b], path[a], -1), n)
        )

    return (
        interval(131, 57, k, 1 + x + y),
        interval(170, 19, 20, 1),
        interval(131, 24, 28, 4),
        interval(131, 28, 29, 1),
        fixed({(170, 215): 1, (215, 170): 1}, 1),
        fixed({(215, 264): 1, (264, 215): 1}, 1),
        interval(170, 44, 45, 1) if not x and y else True,
    )


def close_path(edges, k, x, y, z):
    """Follow the two arms and the intervening wait, if any."""
    direct = dict()
    for a, b in edges:
        direct[a, b[0]] = b[1]

    def assert_path(path):
        for u, v in zip(path, path[1:]):
            assert direct[u, v[0]] == v[1]

    start = (131, 57)
    finish = [(170, 46), (131, k)]
    q = direct[start, 170]
    if not x and not y:
        assert q == 46
        assert_path([start, *finish])
        return
    if x:
        assert q in (44, 45)
        path = [start, (170, q)]
    else:
        assert q == 45 and y
        assert_path([start, (170, 45)])
        # Subtract [44,45] at 170 to continue the comparison from 44.
        path = [(170, 44)]
    if y:
        path.extend([(215, 24), (264, z)])
    path.extend([(215, 25), *finish])
    assert_path(path)


def compare(size):
    groups = Counter()
    for key, w, r, pair in D["trials"](size):
        edges, k, x, y = D["inspect"](w, r, pair)
        _, z = D["arrival"](w, r, 264, 215, 14)
        close_path(edges, k, x, y, z)
        for radius in (2, 3, 4):
            area = D["neighbourhood"](r, radius)
            assert len(area) == {2: 18, 3: 26, 4: 36}[radius]
            a = test(edges, k, x, y, area)
            if all(a[:4]) and (not (x or y) or a[4]) and (not y or a[5]) and a[6]:
                break
        else:
            raise AssertionError((key, x, y, k, z, a))
        groups[len(area)] += 1
    assert sum(groups.values()) == {2: 198, 3: 660, 4: 1485, 5: 321}[size]
    print(size, "extra buyers. Sufficient book counts", groups, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for size in (2, 3, 4, 5):
        compare(size)
