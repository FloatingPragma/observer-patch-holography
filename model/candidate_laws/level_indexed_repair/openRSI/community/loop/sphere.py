"""Compare last paths into worker 0 on both archived Level 0 panels."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "sphere" / "reports.py"))
N = R["N"]
XYZ = range(3)


def matrix(entry):
    return [[entry(i, j) for j in XYZ] for i in XYZ]


def cofactor(g):
    def minor(i, j):
        a, b = (i + 1) % 3, (i + 2) % 3
        p, q = (j + 1) % 3, (j + 2) % 3
        return g[a][p] * g[b][q] - g[a][q] * g[b][p]

    return matrix(minor)


def panels(near, data):
    ns = near[0]
    hist = Counter(), Counter()
    for _, *banks in R["rows"](data):
        for counts, (last, _) in zip(hist, banks, strict=True):
            R["rooted"](near, last)
            pay = [row[k] for row, k in zip(near, last, strict=True)]
            path = []
            for v in ns:
                while pay[v] not in (0, 40):
                    v = pay[v]
                path.append(ns.index(v) if pay[v] == 0 else last[0])
            assert all(path[i] == i for i in path)
            local = [i if pay[v] == 0 else last[0] for i, v in enumerate(ns)]
            marks = 1 + sum(pay[v] == 0 for v in ns)
            assert marks == sum(path[i] == i for i in XYZ)
            counts[tuple(path), marks, path != local] += 1
    return hist


def check(name, hist):
    m, q = matrix(lambda i, j: 0), matrix(lambda i, j: 0)
    classes = Counter()
    wrong = 0
    for (path, k, changed), n in hist.items():
        b = matrix(lambda i, j: int(path[j] == i))
        c = cofactor(b)
        for i in XYZ:
            for j in XYZ:
                m[i][j] += n * b[i][j]
                q[i][j] += n * c[i][j]
        classes[k] += n
        wrong += n * changed
    u, w, v = (classes[k] for k in (1, 2, 3))
    assert u + w + v == N
    assert sum(m[i][i] for i in XYZ) == u + 2 * w + 3 * v
    assert sum(q[i][i] for i in XYZ) == w + 3 * v
    gaps = tuple(a[0][1] - a[1][0] for a in (m, q))
    d = w * w - 4 * u * v
    if name == "Cold":
        assert (u, w, v, d, wrong, gaps) == (
            11971,
            14130,
            6667,
            -119585728,
            415,
            (1062, 1088),
        )
        assert (w + 1539) ** 2 - 4 * u * (v - 1539) == -31591
        assert (w + 1540) ** 2 - 4 * u * (v - 1540) == 47632
    else:
        assert (u, w, v, d, wrong, gaps) == (
            8996,
            16425,
            7347,
            5406177,
            1452,
            (121, 18),
        )
    print(name, "M", m, "C", q)
    print(name, "classes", (u, w, v), "discriminant", d, "changed paths", wrong)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    near, data = R["load"]()
    ns = near[0]
    assert ns == (3, 11, 5) and N == 32768
    a = R["inverse"](near)
    g = matrix(lambda i, j: a[ns[i]][ns[j]] - a[ns[i]][0] - a[0][ns[j]] + a[0][0])
    assert g == matrix(lambda i, j: F(26 if i == j else 7, 40))
    assert cofactor(g) == matrix(lambda i, j: F(627 if i == j else -133, 1600))
    for name, hist in zip(("Cold", "Wilson"), panels(near, data), strict=True):
        check(name, hist)
