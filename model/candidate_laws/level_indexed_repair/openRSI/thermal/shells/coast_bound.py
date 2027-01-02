"""Bound time distortion for a moving load with nonnegative job prices. See COAST_BOUND.md."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "twin_return.py"))
B = T["B"]
W = run_path(str(HERE / "price_bounds.py"))
A, C = 4230, 4650


def column(links, body, columns, grants):
    """The price_bounds residual proof with the whole preparation on the right."""
    scale = W["SCALE"]
    z = [0] * (max(links) + 2)
    rows = [(u, *links[u], scale * grants[u]) for u in sorted(body)]
    for _ in range(480):
        for u, a, b, c, rhs in rows:
            z[u] += 5 * (z[a] + z[b] + z[c] + rhs - 3 * z[u]) // 8
    err = sum(abs(3 * z[u] - z[a] - z[b] - z[c] - rhs) for u, a, b, c, rhs in rows)
    w = {v: sum(z[u] for u in row) for v, row in columns.items()}
    assert err < 7000 and min(w.values()) > err
    assert abs(sum(w.values()) - 206 * scale) <= err
    return w, err


def dates(graph, book, end):
    links, slots, _ = graph
    d = []
    for v, side in ((4224, 4433), (4228, 4437)):
        signed = [
            -links[v][k % 8] if k % 8 < 3 else slots[v][k % 8 - 3] for k in book[v]
        ]
        groups = T["intake"](signed)
        assert len(groups) == end
        assert all(sum(signed[i - 1] == 4025 for i in g) == 1 for g in groups)
        for bit in (8, 16):
            d.append(
                next(
                    (
                        j
                        for j, g in enumerate(groups, 1)
                        if any(
                            signed[i - 1] == side and book[v][i - 1] >> 3 & bit
                            for i in g
                        )
                    ),
                    None,
                )
            )
    return tuple(d)


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    sink, links, _, _, loads, menu, _ = B["A"]["R"]["A"]["load"]()
    arms = {
        (): (10, 14, 9, None),
        (A,): (10, 14, 11, 14),
        (C,): (9, 14, 10, 14),
        (A, C): (9, 14, 10, 14),
    }
    raw = B["data"](T["T"]["FILE"], T["DIGEST"])
    listener = run_path(str(HERE / "listener.py"))
    extended = B["data"](listener["A"]["FILE"], listener["DIGEST"])
    for rev, graph, sources, _ in B["preparations"]():
        _, _, _, _, pre, trials = next(
            row for row in raw if row[:3] == [474962, False, rev]
        )
        # Check all pre-launch admissions by differences of cash and signed books.
        base = sources[None][0]
        grants = Counter(menu["low"])
        for batch in B["A"]["R"]["common"]():
            grants.update(batch)
        counts = Counter()
        for rows in pre:
            for u, row in B["unpack"](rows).items():
                counts[u] += sum(1 if k % 8 < 3 else -1 for k in row)
        assert grants.total() == 206 and all(base[u][0] == 0 for u in (A, C))
        assert all(
            grants[u] == counts[u] + base[u][0] - int(u not in loads) for u in links
        )
        assert sum(base[u][0] for u in loads) == 206
        for rows, budgets, end in (
            (trials, (48, 60), 16),
            (extended[int(rev)][-1], (60, 72), 20),
        ):
            assert (
                extended[int(rev)][:3] == [474962, False, rev]
                and extended[int(rev)][4] == pre
            )
            want = dict(arms)
            if end == 20:
                want[()] = (10, 14, 9, 18)
            for amount in budgets:
                seen = {
                    tuple(arm): dates(graph, B["unpack"](posts), end)
                    for n, arm, posts in rows
                    if n == amount and tuple(arm) in arms
                }
                assert seen == want
    rim = {u for u in links if sink in links[u]}
    body = set(links) - rim
    assert set(grants) | {A, C} <= body and len(rim) == 326
    assert all(u in links[v] for u in body for v in links[u])
    cols = {v: [u for u in links[v] if u in body] for v in rim}
    cols = {v: row for v, row in cols.items() if row}
    assert len(cols) == 322
    w, ew = column(links, body, cols, grants)
    bounds = {A: F(2636214, 10**8), C: F(3287690, 10**8)}
    for u, cap in bounds.items():
        a, ea = W["measure"](links, body, cols, u)
        assert all(a[v] + ea < cap * (w[v] - ew) for v in cols)
        print(u, "cap", cap, "residuals", ea, ew)
    strong = bounds[A] * bounds[C] / (1 + bounds[A])
    assert strong < F(845, 10**6)
    for stop, baseline, both in ((16, 50, 1578), (17, 63, 1973), (18, 75, 2368)):
        # Largest tick / smallest tick on [9, stop] at R.
        extra = F((11 - 9) + (stop - 14), 14 - 11)
        assert extra / bounds[A] > baseline and extra / strong > both
        print(
            "stop",
            stop,
            "distortion must exceed",
            baseline,
            "or",
            both,
            "using C and AC",
        )


if __name__ == "__main__":
    check()
