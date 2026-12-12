"""Paired stationary work with real four-holder charge reversals."""

from fractions import Fraction as F
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linear_sum_assignment

from ....electric import swap_term
from ...row_13.coherent_exit import support
from ...row_13.uniform_release import measure

HERE = Path(__file__).resolve().parent
CELLS = (
    (25, 1),
    (29, 17),
    (67, 65),
    (35, 33),
    (40, 44),
    (41, 61),
    (69, 49),
    (55, 53),
    (57, 77),
)
B = [i for i, _ in CELLS]
U = 10**12


def dual(cost, maximum=False):
    # Floating assignment is just a proposal. Solve the difference constraints
    # at the chosen edges and test the full integer dual plus exact primal.
    C = -cost if maximum else cost
    n = len(C)
    ids, perm = linear_sum_assignment(C.astype(float))
    assert np.array_equal(ids, np.arange(n)) and sorted(perm) == list(range(n))
    chosen = C[ids, perm]
    v = np.zeros(n, object)
    for _ in range(n):
        v = (C - chosen[:, None] + v[perm, None]).min(axis=0)
    u = chosen - v[perm]
    assert np.all(u[:, None] + v[None, :] <= C)
    assert sum(u) + sum(v) == sum(chosen)
    return int(sum(cost[ids, perm])), list(map(int, perm))


def encode(graph, L, q):
    virtual = np.zeros(80, object)
    virtual[B] = -q
    actual = np.zeros(80, object)
    occupied = set()
    centers = []
    for (i, j), a in zip(CELLS, q, strict=True):
        h = j if a == 1 else i
        neighbors = set(graph[h])
        cluster = neighbors | {h}
        assert len(cluster) == 4 and i in cluster and not cluster & occupied
        occupied.update(cluster)
        centers.append(h)
        actual[h] = -3 if a != -3 else 0
        actual[list(neighbors)] = 1
        if a == 1:
            actual[i] = 0
        assert sum(actual[list(cluster)]) == -a
    assert occupied.isdisjoint(measure.END) and len(occupied) == 36
    assert np.array_equal(virtual - L[:, centers].sum(axis=1), actual)
    return actual, virtual, centers


def run(mounted=False):
    data, g = support.source(mounted)
    meter = measure.Meter(g)
    H = meter.exact
    den = int(meter.den)
    edges = sorted(g.edges)
    inc = np.array(
        [[int(k == i) - int(k == j) for i, j in edges] for k in range(80)], object
    )
    L = inc @ inc.T
    assert np.array_equal(L @ H @ L, den * L)
    cell_sites = set().union(*({a} | set(g[a]) for t in CELLS for a in t))
    assert cell_sites.isdisjoint(set(measure.END) | {0, 4, 8, 12, 15})
    assert all(g.has_edge(i, j) for i, j in CELLS)
    # A stationary calibration on 18 placements of one lower and three
    # common colours. The port 0--4 is not used to choose a pairing.
    held = H[0] - H[4]

    def report(a, b):
        return [int(a * U // b), int(-(-a * U // b))]

    layouts = {}
    for sites in (measure.END, measure.NEUTRAL):
        A = list(sites[:-1])
        calibration = np.array(
            [held[[8, 12, 15]].sum() - 3 * held[i] for i in A + B], object
        )
        stats = {}
        bills = []
        for name, sector in (("neutral", 0), ("positive", 1)):
            w = np.array(list(support.sharp_words(sector)), object)[:, :9]
            y, v, centers = map(np.array, zip(*(encode(g, L, q) for q in w)))
            x = np.eye(80, dtype=object)[A].T
            x = w @ x.T
            assert np.all(x.sum(axis=1) == sector * 3)
            assert np.all((x + y).sum(axis=1) == 0)
            assert all(
                ((x + y) == c).sum(axis=1).tolist() == [9 * mul] * 81
                for c, mul in [(1, 3), (-3, 1)]
            )

            def grid(a, b):
                return (
                    (a @ H * a).sum(axis=1)[:, None]
                    + (b @ H * b).sum(axis=1)[None, :]
                    + 2 * a @ H @ b.T
                )

            C = grid(x, y)
            Z = grid(x, v)
            assert np.all(C - Z == (15 + 6 * sector) * den)
            # On every seam load the change when the stationary stars
            # are added is exactly the union of local inward unit pulses.
            assert np.array_equal((y - v) @ H @ inc, -den * inc[centers].sum(axis=1))
            truth = (x @ held)[:, None] + (y @ held)[None, :]
            pred = -(w @ calibration[:9])[:, None] + (w @ calibration[9:])[None, :]
            assert np.array_equal(3 * truth, pred)
            # A separate terminal stroke. Price the full field with and
            # without both targets, keeping the visitor and its returns.
            probe = np.zeros(80, object)
            probe[[8, 12, 15]] = 1
            probe[0] = -3
            shift = np.zeros(len(edges), object)
            shift[edges.index((0, 4))] = swap_term(5, 0).flux * den

            def stroke(q):
                e = q @ H @ inc
                return F(int((e + shift) @ (e + shift) - e @ e), 18 * den**2)

            bill = stroke(probe + x[0] + y[0]) - stroke(probe)
            assert bill == F(truth[0, 0], 3 * den)
            pick = np.unravel_index(np.abs(truth).argmax(), truth.shape)
            lo, p = dual(C)
            hi, q = dual(C, True)
            stats[name] = dict(
                least_perm=p,
                largest_perm=q,
                least=report(lo, 18 * den * 81),
                largest=report(hi, 18 * den * 81),
                matched=report(int(C.trace()), 18 * den * 81),
                stars=str(F(15 + 6 * sector, 18)),
                held=dict(
                    exchange_difference=report(bill, 1),
                    first=report(int(truth[0, 0]), den),
                    pair=list(map(int, pick)),
                    reading=report(int(truth[pick]), den),
                ),
            )
            bills.append((lo, hi, int(C.trace()), int(C.sum())))
        a, b = bills
        for key, i, j in (
            ("least", 0, 1),
            ("largest", 1, 0),
            ("matched", 2, 2),
            ("independent", 3, 3),
        ):
            delta = F(a[i] - b[j], 18 * den * 81 * (81 if i == 3 else 1))
            assert (delta > 0) == (key != "least")
            assert delta + F(1, 3) > F(13, 100)
            stats[key] = dict(
                whole=report(delta, 1), corrected=report(delta + F(1, 3), 1)
            )
        layouts[str(sites[-1])] = dict(core=A, **stats)
    return dict(
        release=data["release"],
        manifest_sha256=data["level1_manifest_sha256"],
        archive_sha256=data["sphere_sha256"],
        input_sha256=support.HASH,
        unit=U,
        cells=list(map(list, CELLS)),
        held=[0, 4],
        layouts=layouts,
    )


if __name__ == "__main__":
    data = run("--archive" in sys.argv)
    p = HERE / "result.json"
    if "--write" in sys.argv:
        p.write_text(json.dumps(data, indent=2) + "\n")
    assert json.loads(p.read_bytes()) == data
    for k, v in data["layouts"].items():
        print(
            k,
            {
                i: t
                for i, t in v.items()
                if i in ("least", "largest", "matched", "independent")
            },
            v["neutral"]["held"],
            v["positive"]["held"],
        )
