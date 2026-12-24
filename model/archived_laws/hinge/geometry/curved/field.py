"""Match the field anchors after the common forecast and check the field equations."""

from fractions import Fraction as F
from collections import Counter
from itertools import product
import sympy as sp

from ..packets import lanes, mean
from ..causal.books import compress, relation
from ..causal.verify import audit_pages, all_pairs
from .inverse import predict, HOMES


def chart(entries, books, coords):
    pred, sizes, blocks = compress(entries, books)
    past, _, _ = relation(pred)
    audit_pages(entries, books, blocks, past)
    assert len(coords) == len(blocks) == 600
    summary = all_pairs(coords, past, sizes)
    assert summary["deleted_axis_extra_edges_at_least"] > 0
    shift = max(t for t, *_ in coords) + 2
    unique = set()
    where = {}
    for k, ((t, x, y, z), block) in enumerate(zip(coords, blocks, strict=True)):
        offset = 7 * (t - shift) - 2 * x - 3 * y - 6 * z
        m = len(block) + 1
        for r, label in enumerate(block, 1):
            u = F(offset * m + 7 * r, 7 * m)
            unique.add(u)
            if label[2] <= 4061:
                where[label] = (k, r, u)
    assert summary["events"] == len(unique) == 270557
    summary.update(
        distinct_null_coordinates=len(unique),
        blocks=len(blocks),
        book_lengths=list(map(len, books)),
    )

    def precedes(a, b):
        i, p, _ = where[a]
        j, q, _ = where[b]
        return p < q if i == j else bool(past[j] >> i & 1)

    return summary, where, precedes


def labels(book):
    seen = Counter()
    out = []
    for edge, _ in book:
        pair = tuple(sorted(edge))
        seen[pair] += 1
        out.append((*pair, seen[pair]))
    return out


def bounds(nodes):
    """Dimensionless certified lower bounds. Factor out 4π G gain²."""
    dates = sorted(nodes)
    lo, hi = dates[0], dates[-1]
    slopes = [
        (nodes[r] - nodes[left]) ** 2 / (r - left) for left, r in zip(dates, dates[1:])
    ]
    earlier = sum((left - lo) * d for left, d in zip(dates[:-1], slopes, strict=True))
    later = sum((hi - r) * d for r, d in zip(dates[1:], slopes, strict=True))
    assert min(earlier, later) > 0

    def lower(q):
        return str(F(q * 10**9 // 1, 10**9))

    return dict(
        u_min=str(lo),
        u_max=str(hi),
        slope=lower(sum(slopes)),
        expansion=lower(earlier),
        contraction=lower(later),
    )


def collect(journals, public, entries, ids, coords):
    forecasts = [predict(i, book, public) for i, book in enumerate(journals)]
    y = forecasts[0][1]
    assert all(other == y for _, other in forecasts)
    # Only after the forecast is fixed, locate the joint events and compare readings.
    pinned, where, precedes = chart(entries, ids, coords)
    cuts, anchors, profile, first_digits = {}, {}, {}, {}
    for i, book in enumerate(journals):
        names = labels(book)
        at = forecasts[i][0]
        cuts[i] = names[at - 1]
        peers, _, rx, _, clock = lanes(book, i, 6, 8)
        # Last three packet words in each incoming lane are ordinary 6, 7, 8.
        starts = [
            [k for k in range(clock[0], len(book), 6) if book[k][0] == (j, i)][-3:]
            for j in peers
        ]
        for t in range(6, 9):
            offsets = [seq[t - 6] for seq in starts]
            assert min(offsets) >= at and max(offsets) + 6 == clock[t]
            first_digits[i, t] = [names[k] for k in offsets]
        for t in range(1, 9):
            end = clock[t]
            assert book[end - 1][0][1] == i
            event = names[end - 1]
            assert mean(rx[t]) == y[i, t]
            u = where[event][2]
            assert u not in profile
            profile[u] = y[i, t]
            anchors[i, t] = (event, end)
    assert len(profile) == 160
    # Cross-check separately whose targets are in whose strict recorded future.
    targets = {(i, t): event for (i, t), (event, _) in anchors.items() if t >= 6}
    assert len(targets) == 60
    after = {
        a: {k for k, e in targets.items() if precedes(cut, e)}
        for a, cut in cuts.items()
    }
    before = sum(precedes(e, cut) for e in targets.values() for cut in cuts.values())
    assert all((i, t) in after[i] for i, t in targets)
    wholly = {
        h: {
            target
            for target, pages in first_digits.items()
            if all(precedes(cuts[h], e) for e in pages)
        }
        for h in HOMES
    }
    assert all((h, t) in wholly[h] for h, t in targets)
    assert all(wholly[h] <= after[h] for h in HOMES)
    fields = []
    for (i, t), (eid, page) in anchors.items():
        fields.append([i, t, page, list(eid), str(where[eid][2]), str(y[i, t])])
    return dict(
        verified=pinned,
        bounds=bounds(profile),
        local_cuts=[
            dict(
                home=i,
                write=forecasts[i][0],
                event=cuts[i],
                late_in_future=len(after[i]),
                all_digits_in_future=len(wholly[i]),
            )
            for i in HOMES
        ],
        late_pairs_in_future=sum(map(len, after.values())),
        late_pairs_in_past=before,
        late_all_digits_common_future=sorted(set.intersection(*wholly.values())),
        late_common_future=sorted(set.intersection(*after.values())),
        columns=["home", "triplet", "local_write", "event", "u", "predicted_mean"],
        anchors=fields,
    )


def tensors():
    u, v, x, y = sp.symbols("u v x y")
    b = sp.Function("b")(u)
    f = sp.Function("f")(u)
    coord = u, v, x, y
    metric = (
        sp.Matrix([[0, -1, 0, 0], [-1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]) / b**2
    )
    inv = metric.inv()
    J = range(4)

    def d(a, i):
        return sp.diff(a, coord[i])

    c = {
        (i, j, k): sum(
            inv[i, m] * (d(metric[m, j], k) + d(metric[m, k], j) - d(metric[j, k], m))
            for m in J
        )
        / 2
        for i, j, k in product(J, repeat=3)
    }

    def ric(i, j):
        return sp.simplify(
            sum(
                d(c[k, i, j], k)
                - d(c[k, i, k], j)
                + sum(c[k, i, j] * c[m, k, m] - c[k, i, m] * c[m, j, k] for m in J)
                for k in J
            )
        )

    grad = sp.Matrix([d(f, i) for i in J])
    assert (grad.T * inv * grad)[0] == 0
    assert sum(d((inv * grad)[i] / b**4, i) for i in J) == 0
    R = sp.Matrix(4, 4, ric)
    assert R == sp.diag(2 * sp.diff(b, u, 2) / b, 0, 0, 0) and (inv * R).trace() == 0
    G = sp.symbols("G", positive=True)
    assert sp.simplify(
        R.subs(sp.diff(b, u, 2), 4 * sp.pi * G * sp.diff(f, u) ** 2 * b)
        - 8 * sp.pi * G * grad * grad.T
    ) == sp.zeros(4)
    # Timelike probes with dv/dλ=1/2, du/dλ=b² and fixed transverse coordinates.
    U = sp.Matrix([b**2, sp.S.Half, 0, 0])
    assert (U.T * metric * U)[0] == -1

    def rate(q):
        return sp.simplify(b**2 * d(q, 0))

    for i in J:
        assert (
            sp.simplify(
                rate(U[i])
                + sum(c[i, j, k] * U[j] * U[k] for j, k in product(J, repeat=2))
            )
            == 0
        )
    assert sp.simplify(rate(rate(1 / b)) * b + (U.T * R * U)[0] / 2) == 0
    return dict(
        ricci_uu=str(R[0, 0]),
        scalar_curvature=0,
        wave=0,
        einstein_residual=0,
        probe_norm=-1,
        probe_acceleration=0,
        transverse_tide_residual=0,
    )
