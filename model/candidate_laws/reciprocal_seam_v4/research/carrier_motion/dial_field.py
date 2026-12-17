"""The transverse electric comparison on the seven registered holders and three branches.

All face corners, including both ends of each missing link, count towards
area. Stop at a proven domain of dependence before truncating any signal.
"""

import json
from collections import deque
from functools import cache
from math import lcm

import numpy as np

from ...openwave.row_27 import guide_scale
from . import axis_words as w
from . import registration

RADIUS = 5
NAMES = "123456XYWZ"
READ = (2, 1, 1, 0, 0, 1, 1, 0, 0, 1)


def more(owners):
    extra = w.guide.registration()[w.ENTRY][1]
    return owners + [extra[i, 0][0] for i in (2, 4, 5)]


MOUNT = w.HERE / "dial_window.json"
SLOTS = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (2, 6), (1, 7), (3, 8), (4, 9))


def rings(owners, read, radius=RADIUS):
    # Trace BOTH directions of every link incident to any possible
    # transmitter or receiver. Distances here only bound computation.
    q = deque()
    for x in owners:
        for y in read(x):
            if y > 0:
                q.extend([(x, y, 0), (y, x, 0)])
    seen = set()
    result = []
    while q:
        x, y, d = q.popleft()
        if (x, y) in seen:
            continue
        col = {}
        stack = [(x, y)]
        size = 0
        while stack:
            a, b = stack.pop()
            if (a, b) in seen:
                continue
            seen.add((a, b))
            size += 1
            assert size < 2048
            other = read(b)
            on = a in other
            assert (b if on else -b) in read(a)
            k = other.index(a if on else -a)
            stack.append((b, abs(other[(k + 1) % 3])))
            if on:
                e = tuple(sorted((a, b)))
                col[e] = col.get(e, 0) + (1 if a < b else -1)
                if d < radius:
                    q.append((b, a, d + 1))
            else:
                stack.append((b, a))
        assert size % 6 == 0 and size > 0
        result.append((d, size // 6, {e: c for e, c in col.items() if c}))
    return result


def extract():
    source = w.apparatus(True)[0]
    root = guide_scale.ROOT
    path = root / "manifest.json"
    assert registration.digest(path) == source["manifest_sha256"]
    meta = json.loads(path.read_bytes())

    def table(name, dtype, width):
        p = root / "material" / name
        assert (
            p.stat().st_size
            == meta["files"][guide_scale.RUN + "/material/" + name]["bytes"]
        )
        return np.memmap(p, mode="r", dtype=dtype, shape=(meta["owners"], width))

    keys = table("keys.u64", "<u8", 1)[:, 0]
    adj = table("neighbors.u32", "<u4", 3)
    back = table("reverse.u8", "u1", 3)
    electric = table("electric.i8", "i1", 8)
    rows = table("rows.u8", "u1", 48)
    core = table("core-mask.u8", "u1", 1)[:, 0]
    raw = json.loads(guide_scale.OUT.read_bytes())["rows"][w.ENTRY]
    index = {r[1]: r[0] for r in raw}
    keep = {}

    def read(x):
        if x in keep:
            return keep[x]
        assert len(keep) < 5000
        i = index[x]
        assert int(keys[i]) == x and core[i] and rows[i, 47] == 1
        ids = []
        for k in range(3):
            j, b = int(adj[i, k]), int(back[i, k])
            assert 0 <= j < len(keys) and b < 3 and adj[j, b] == i and back[j, b] == k
            y = int(keys[j])
            assert index.setdefault(y, j) == j and y > 0
            dec = int(rows[i, 4 + k]) >> 4
            assert dec == (int(rows[j, 4 + b]) >> 4)
            v = int(electric[i, k])
            assert (v == -128) == (dec == 3)
            assert int(electric[j, b]) == (-v if dec != 3 else -128)
            ids.append(y if dec != 3 else -y)
        keep[x] = ids
        return ids

    sites = more(source["holders"])
    cells = rings(sites, read)
    return {
        "source": source,
        "sites": sites,
        "radius": RADIUS,
        "cell_count": len(cells),
        "reading": "Bounded enrolled slot extract in local cyclic order. Negative means no seam. Source coordinates are not used.",
        "rows": [[x, *keep[x]] for x in sorted(keep)],
    }


def window(radius=RADIUS):
    data = json.loads(MOUNT.read_bytes())
    names = data["sites"]
    nxt = {x: r for x, *r in data["rows"]}
    cells = rings(names, nxt.__getitem__, radius)
    edges = sorted({e for _, _, col in cells for e in col})
    C = np.zeros((len(edges), len(cells)), dtype=int)
    for k, (_, _, col) in enumerate(cells):
        for e, v in col.items():
            C[edges.index(e), k] = v

    def row(a, b):
        pair = tuple(sorted((a, b)))
        return (
            (edges.index(pair), 1 if a < b else -1)
            if b > 0 and pair in edges
            else (-1, 0)
        )

    modes = np.array([row(a, b) for a in names for b in nxt[a]])
    charge = np.array([row(names[i], names[j]) for i, j in SLOTS])
    assert np.all(charge[:, 1] != 0)
    return data["source"], C, [a for _, a, _ in cells], modes, charge


def path():
    """Booked preparations with one positive third, initially at X."""
    incidence = np.zeros((10, 9), dtype=int)
    for i, (a, b) in enumerate(SLOTS):
        incidence[a, i] = 1
        incidence[b, i] = -1
    paths = np.rint(np.linalg.inv(np.vstack([incidence.T, np.eye(10)[6]]))).astype(int)[
        :, :9
    ]
    assert np.array_equal(
        paths @ incidence.T, np.eye(10, dtype=int) - np.eye(10, dtype=int)[6]
    )
    return paths


def contrasts(n):
    basis = np.eye(n, dtype=int)
    return np.stack(
        [
            3 * basis[i] - sum(basis[j] for j in nbrs)
            for i, nbrs in (
                [(2, (1, 3, 6))]
                if n == 7
                else [(1, (0, 2, 7)), (2, (1, 3, 6)), (3, (2, 4, 8)), (4, (3, 5, 9))]
            )
        ]
    )


def components(modes, C):
    return C[modes[:, 0]] * modes[:, 1, None]


@cache
def history(radius=RADIUS):
    """Exact face recurrence after the handoff. Keep a common integer
    denominator for all observers at each opportunity."""
    source, C, A, m, z = window(radius)
    ports = components(m, C)
    drive = components(z, C)
    initial = drive.T @ path().T
    assert not (initial @ contrasts(10).T).any()
    mult = lcm(*(int(x) for x in A))
    weights = mult // np.array(A)
    early = (ports * weights) @ ports.T
    fac = 9 * mult
    k = (C.T @ C) * weights
    old = np.zeros_like(initial, dtype=object)
    b = initial.astype(object)
    x = np.zeros((30, 10), dtype=object)
    output = []
    # b_t is the signed face response divided by the field step.
    for tick in range(1, 2 * radius + 3):
        x = x * fac - (ports * weights) @ b
        output.append((x, fac**tick))
        old, b = b, 2 * fac * b - k @ b - fac * fac * old
    return source, early, 3 * mult, output


def table(i, n=7):
    """Rows are observed electric changes, columns are reference launches."""
    from fractions import Fraction

    y = 3 * i + READ[i]
    return [[Fraction(v, b) for v in x[y, :n]] for x, b in history()[-1]]


def matrix(rows, n):
    import sympy as sp

    times = (3, 6, 9) if n == 7 else (3, 6, 9, 10, 12)
    means = [rows[j - 1][:n] for j in times]
    squares = [[v * v for v in row] for row in means[: 3 if n == 7 else 4]]
    return sp.Matrix([[1] * n, *means, *squares])


def horizon_check(x):
    import sympy as sp

    n = x.cols
    T = x.inv()
    # An exact rational left inverse and a bound on probability l1 error.
    assert T * x == sp.eye(n)
    mult = sum(abs(q) for q in T[:, 1:])
    return int(sp.ceiling(mult))


def run():
    import sympy as sp

    source, taps, d, _seq = history()
    observers = []
    for i, home in enumerate(json.loads(MOUNT.read_bytes())["sites"]):
        r = table(i, 10)
        windows = {}
        for n in (7, 10):
            early = sp.Matrix([row[:n] for row in r[:5]])
            assert early.rank() == 5
            assert early * sp.Matrix(contrasts(n).T) == sp.zeros(5, n - 6)
            a = matrix(r, n)
            assert a.det() != 0
            control = sp.Matrix(contrasts(n).T)
            # The signed readings are blind. Squaring adds n-6 scalar
            # directions independently, even with mean nuisance offsets.
            nonlinear = sp.Matrix([[q * q for q in row[:n]] for row in r[:10]])
            assert (nonlinear * control).rank() == n - 6
            windows[n] = {
                "five_mean_rank": early.rank(),
                "determinant": str(a.det()),
                "l1_error_multiplier": horizon_check(a),
            }
        delta = sum(r[2][j] ** 2 for j in (1, 3, 6)) / 3 - r[2][2] ** 2
        assert delta > 0
        observers.append(
            {
                "receiver": home,
                "slot": READ[i],
                "third_stop_square_difference": str(delta),
                "rank_checks": windows,
                "local_electric_shifts": [[str(q) for q in row] for row in r],
            }
        )
    return {
        "source": source,
        "registered_window_sha256": registration.digest(MOUNT),
        "scope": "Held matter after charge transfer. Signed electric changes on the enrolled face field. A separate local comparison per stop. Exact sensitivities conditional on the handoff of the written flux plus a common calibrated field background.",
        "markers": NAMES,
        "prompt_denominator": d,
        "prompt_numerators": taps.tolist(),
        "receivers": observers,
    }


if __name__ == "__main__":
    import sys

    print(json.dumps(extract() if "--mounted" in sys.argv else run(), indent=1))
