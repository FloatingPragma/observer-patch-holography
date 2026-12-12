"""Infer weak charges from compatible closed preparations. Test the sources separately."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
RELEASE = "20261203-electric-seams-v1"
MANIFEST = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
NPZ = "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e"
ARCHIVE = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations/level1"
)
KEYS = ("A", "B", "C")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def load_chart(mounted=False):
    p = LAW / "runs/level1-seed2026120113.npz"
    assert digest(p) == NPZ
    with np.load(p) as z:
        assert int(z["seed"]) == 2026120113 and int(z["level"]) == 1
        rows, peers, back, electric = (
            z[k].astype(int)
            for k in ("primary_rows", "neighbors", "reverse", "electric")
        )
    if mounted:
        mf = ARCHIVE / "manifest.json"
        assert digest(mf) == MANIFEST and digest(ARCHIVE / p.name) == NPZ
        info = json.loads(mf.read_bytes())
        assert info["closure_certified"] and info["release"] == RELEASE
        for name, arr, dtype in (
            ("rows.u8", rows, "u1"),
            ("neighbors.u32", peers, "<u4"),
            ("reverse.u8", back, "u1"),
            ("electric.i8", electric, "i1"),
        ):
            f = ARCHIVE / "material" / name
            assert digest(f) == info["files"]["level1/material/" + name]["sha256"]
            np.testing.assert_array_equal(
                np.fromfile(f, dtype=dtype).reshape(arr.shape), arr
            )
    edges = {}
    for i, j in product(range(80), range(3)):
        p, q = int(peers[i, j]), int(back[i, j])
        assert peers[p, q] == i and back[p, q] == j
        enrolled = bool(rows[i, 7] & (1 << j) and rows[p, 7] & (1 << q))
        assert enrolled == (electric[i, j] != -128)
        if enrolled:
            assert electric[i, j] == -electric[p, q]
            rank = int(rows[i, 8 + 2 * j] + 256 * rows[i, 9 + 2 * j])
            assert rank == rows[p, 8 + 2 * q] + 256 * rows[p, 9 + 2 * q]
            if i < p:
                edges[i, p] = rank
    assert len(edges) == 105
    home = rows[:, 0]
    native = dict(
        load=int(home.sum()),
        initial_doubles=int((home == 2).sum()),
        initial_vacancies=int((home == 0).sum()),
        colour=int((electric[:, 5] == 1).sum()),
        initial_thirds=int(electric[:, 5].sum()),
        settled_thirds=int(electric[:, 6].sum()),
    )
    return edges, native


def layouts():
    bank = LAW / "openwave/row_23/price_spectrum/records.json"
    assert (
        digest(bank)
        == "2793829c75ecd0820c890a5cfc40a6f33b79c1c81065deef7eb9cc6fa4aecff0"
    )
    j = json.loads(bank.read_text())
    assert j["archive_sha256"] == NPZ and j["manifest_sha256"] == MANIFEST
    assert j["pairs"] == [[1, 3], [10, 11], [25, 66]] and j["receiver"] == [52, 56]
    assert j["banks"][0]["reader"] == 1
    # First two recipes are specified by free_response and incident_response.
    return {
        "A": ([1], [3], [12, 19, 45]),
        "B": ([1], [3, 18], [0, 4, 5]),
        "C": ([1, 10, 25], [3, 11, 66], j["banks"][0]["colour_owners"] + [56]),
    }


def inventory(layout):
    doubles, vacant, colours = layout
    assert len(set(doubles + vacant + colours)) == sum(map(len, layout))
    assert all(0 <= i < 80 for i in doubles + vacant + colours)
    return len(doubles), len(colours), 80 - sum(map(len, layout))


def projected_counts():
    result = {}
    for key, layout in layouts().items():
        d, c, n = inventory(layout)
        result[key] = [(d + a, d + n - a, c) for a in range(n + 1)]
    return result


def wedge(x, y):
    return (
        x[1] * y[2] - y[1] * x[2],
        x[2] * y[0] - y[2] * x[0],
        x[0] * y[1] - y[0] * x[1],
    )


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def fits():
    rows = projected_counts()
    feasible = []
    best = None
    # Fix u+v=1 only for units. A,B have the same positive number of
    # colours but different parities of total weak counts.
    for a, x in enumerate(rows["A"]):
        for b, y in enumerate(rows["B"]):
            u, v, c = wedge(x, y)
            assert u + v
            for h, z in enumerate(rows["C"]):
                det = dot((u, v, c), z)
                if not det:
                    feasible.append(
                        [a, b, h, str(F(u, u + v)), str(F(v, u + v)), str(F(c, u + v))]
                    )
                    continue
                # With u+v=1, residuals lie in a plane. The l1 norm of
                # its normal gives the exact minimax distance from zero.
                beta = z[0] - z[1]
                normal = (
                    3 * (y[0] - y[1]) - beta,
                    beta - 3 * (x[0] - x[1]),
                    x[0] - x[1] - y[0] + y[1],
                )
                norm = sum(map(abs, normal))
                assert abs(dot(normal, (x[1], y[1], z[1]))) * 3 == abs(det)
                if best is None or abs(det) * best[1] < best[0] * 3 * norm:
                    best = abs(det), 3 * norm, (a, b, h)
    dropped = {}
    for i, j in combinations(KEYS, 2):
        k = next(key for key in KEYS if key not in (i, j))
        choices = []
        for x, y in product(rows[i], rows[j]):
            u, v, c = wedge(x, y)
            if (u + v) and 0 < F(u, u + v) < 1 and F(c, u + v) < 0:
                charges = [F(r, u + v) for r in (u, v, c)]
                if all(dot(q, charges) for q in rows[k]):
                    choices.append(
                        (
                            sum(abs(z.numerator) + z.denominator for z in charges),
                            x,
                            y,
                            charges,
                        )
                    )
        _, x, y, charges = min(choices)
        dropped[k] = {i: x, j: y, "charges": list(map(str, charges))}
    return dict(
        tested=int(np.prod([len(r) for r in rows.values()])),
        feasible=feasible,
        min_incompatible_error=str(F(best[0], best[1])),
        example=best[2],
        omit=dropped,
    )


def half_margin():
    # At u=v=1/2 the residuals are N/2 + colour_count * (c-1/2).
    candidates = [
        (F(abs(80 * j - 79 * i), 2 * (i + j)), i, j)
        for i in range(79)
        for j in range(78)
        if i + j
    ]
    error, i, j = min(candidates)
    return dict(
        min_error=str(error), counts=[i, j], colour=str(F(1, 2) - F(159, 2 * (i + j)))
    )


def label(layout, nupper, hidden=0):
    doubles, vacant, colours = layout
    weak = sorted(set(range(80)) - set(doubles + vacant + colours))
    assert 0 <= hidden <= len(weak) and 0 <= nupper <= len(weak) - hidden
    labels = ["L"] * 80
    for ids, x in [
        (doubles, "D"),
        (vacant, "V"),
        (colours + weak[:hidden], "C"),
        (weak[hidden : hidden + nupper], "U"),
    ]:
        for i in ids:
            labels[i] = x
    return labels


def source(labels, charges):
    u, v, c = charges
    return [dict(D=u + v, V=0, U=u, L=v, C=c)[x] for x in labels]


def balance(edges, q):
    # Tree calibration for feasibility only. Circulation and minimum field
    # work play no role in the sum of signed outward readings.
    order = [0]
    parent = {0: None}
    for i in order:
        for edge in edges:
            if i in edge:
                j = sum(edge) - i
                if j not in parent:
                    parent[j] = i
                    order.append(j)
    assert len(order) == 80
    field = dict.fromkeys(edges, 0)
    pending = q.copy()
    for i in reversed(order[1:]):
        p = parent[i]
        field[min(p, i), max(p, i)] = pending[i] if i < p else -pending[i]
        pending[p] += pending[i]
    assert pending[0] == sum(q)
    return field


def divergence(field):
    total = [0] * 80
    for (a, b), amount in field.items():
        total[a] += amount
        total[b] -= amount
    return total


def settle(edges, labels):
    stocks = labels.copy()
    writes = []
    for (a, b), rank in sorted(edges.items(), key=lambda kv: kv[1]):
        if {stocks[a], stocks[b]} == {"D", "V"}:
            writes.append([rank, a, b])
            # Both written orders give two singles. Later activation
            # depends only on the load class.
            stocks[a] = stocks[b] = "single"
    return writes


def follow(edges):
    record = {}
    for key, layout in layouts().items():
        d, c, n = inventory(layout)
        pre = label(layout, n)
        q = source(pre, (0, -3, 1))
        field = balance(edges, q)
        assert divergence(field) == q
        strict = settle(edges, pre)
        assert pre[79] == "U"
        spare = pre.copy()
        spare[79] = "V"
        assert strict == settle(edges, spare) and source(spare, (0, -3, 1)) == q
        # If colour counts are not identified, retain total loads,
        # parent, trace, and all the same material activation decisions.
        k, nu = dict(A=(36, 41), B=(39, 33), C=(42, 26))[key]
        alternative = label(layout, nu, k - c)
        quarter = (F(-3, 4), F(-9, 4), 1)
        q2 = source(alternative, quarter)
        assert divergence(balance(edges, q2)) == q2 and strict == settle(
            edges, alternative
        )
        assert all(sum(source(label(layout, a), quarter)) for a in range(n + 1))
        # For the declared inventories the same relative-only updates
        # allow halves if a compensator outside the list is admitted.
        half_total = sum(source(pre, (F(-3, 2), F(-3, 2), 1)))
        record[key] = dict(
            layout=layout,
            total_load=n + c + 2 * d,
            weak=n,
            exhaustive_schedule=strict,
            quarter_control=dict(C=k, U=nu, L=alternative.count("L")),
            half_residual_thirds=str(half_total),
        )
    return record


def delivery(edges):
    # Relocate the unused vacancy from 18 to 79. Choose a shortest
    # booked path from 1 avoiding 3. Keep the face step parked.
    from model.candidate_laws.reciprocal_seam.electric import repair_terms, swap_term

    labels = label(([1], [3, 79], [0, 4, 5]), 74)
    assert settle(edges, labels) == [[36, 1, 3]]
    paths = [[1]]
    seen = {1, 3}
    for path in paths:
        a = path[-1]
        if a == 79:
            break
        for edge in sorted(edges):
            if a in edge and (b := sum(edge) - a) not in seen:
                seen.add(b)
                paths.append([*path, b])
    assert path[-1] == 79
    outward = list(zip(path[:-1], path[1:], strict=True))
    transposition = outward + outward[-2::-1]
    home = [{"D": 6, "V": 0, "C": 1, "U": 4}[x] for x in labels]
    background = balance(edges, source(labels, (0, -3, 1)))
    results = []
    for term in repair_terms(6, 0, background[1, 3]):
        post = home.copy()
        post[1], post[3] = term.left, term.right
        field = background.copy()
        field[1, 3] = term.flux
        after = field.copy()
        stock = post.copy()

        def book(word):
            for i, j in word:
                edge = min(i, j), max(i, j)
                sign = 1 if i < j else -1
                t = swap_term(stock[i], stock[j], sign * field[edge])
                stock[i], stock[j] = t.left, t.right
                field[edge] = sign * t.flux

        book(transposition)
        assert stock[1] == 0 and stock[79] == post[1] and stock[3] == post[3]
        assert all(stock[i] == post[i] for i in range(80) if i not in {1, 79})
        left, right = (divergence(field)[i] for i in (79, 3))
        assert left + right == -3
        book(reversed(transposition))
        assert stock == post and field == after
        results.append([*term.collar, str(term.amplitude), left, right])
    # On unmeasured copies, the inverse birth on the returned column.
    assert sum(F(r[2]) ** 2 for r in results) == 1
    return dict(parked_route=path, orders=results)


def run(mounted=False):
    edges, native = load_chart(mounted)
    return dict(
        release=RELEASE,
        manifest_sha256=MANIFEST,
        archive_sha256=NPZ,
        primary=native,
        prepared=follow(edges),
        delivery=delivery(edges),
        half=half_margin(),
        counts=fits(),
    )


if __name__ == "__main__":
    import sys

    print(json.dumps(run("--archive" in sys.argv), indent=2))
