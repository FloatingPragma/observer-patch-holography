"""Minimum local books for a distributed forecast. See TWO_BOOKS.md."""

from collections import Counter
from pathlib import Path
from runpy import run_path

T = run_path(str(Path(__file__).with_name("twin_return.py")))
K, L, R = T["K"], T["L"], T["R"]
A, M, C = T["T"]["INNER"]


def right(row):
    """Use one sign at a time. A negative sign closes an intake."""
    groups = []
    payers = set()
    for i, v in enumerate(row, 1):
        if v > 0:
            payers.add(v)
        elif payers:
            assert K in payers
            groups.append(payers)
            payers = set()
            if len(groups) == 7:
                return (4027 in groups[6], 4437 in groups[5], 4437 in groups[6]), i
    raise AssertionError("incomplete seventh intake")


def observe(graph, book):
    links, slots, _ = graph
    signed = {
        u: [-links[u][v % 8] if v % 8 < 3 else slots[u][v % 8 - 3] for v in row]
        for u, row in book.items()
    }
    # Neither local stopping rule sees the other record or the predictions.
    (a, m, c0), r = right(signed[R])
    c1 = 4433 in signed[L][18:20]
    assert not c1 or m
    sample = (a, m, c1 if m else c0)
    cuts = {(R, r), (L, 20)}
    assert all(not (k >> 3) & 24 for u, n in cuts for k in book[u][:n])

    # Check the dates and contacts by replaying the target book after the forecast.
    prediction = T["forecast"](*sample)
    results, hits = zip(
        *(T["detector"](book[K], slots[K], bit) for bit in (8, 16)), strict=True
    )
    assert results == prediction
    first = min(i for group in hits for _, i in group)
    turn = min(j for j, _ in results)
    start = [i for i, v in enumerate(signed[K], 1) if v < 0][3 * (turn - 1)]
    pred, _ = T["G"]["P"]["ORIG"]["GRAPH"](signed)
    assert cuts <= T["ancestors"](pred, (K, start))
    # For the lower bound, even allow the last posting before the hit.
    lengths = Counter(u for u, _ in T["ancestors"](pred, (K, first - 1)))
    return sample, results, {u: book[u][:n] for u, n in lengths.items()}


def separates(left, right, records):
    # Include all locally visible bytes up to the deadline and even allow
    # advance knowledge of the extra purchase on one's own seat.
    f, x = records[left]
    g, y = records[right]
    assert f != g
    candidates = set(left) ^ set(right)
    for u in x.keys() | y.keys():
        p, q = x.get(u, b""), y.get(u, b"")
        if not p.startswith(q) and not q.startswith(p):
            candidates.add(u)
    return candidates


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = T["B"]["data"](T["T"]["FILE"], T["DIGEST"])
    bases = list(T["B"]["preparations"]())
    for rev in (False, True):
        [(placement, muted, flag, sites, pre, trials)] = [
            row for row in raw if row[:3] == [474962, False, rev]
        ]
        graph = bases[int(rev)][1]
        panel = {}
        assert len(trials) == 80
        for n, arm, rows in trials:
            sample, observed, words = observe(graph, T["B"]["unpack"](rows))
            assert sample == tuple(u in arm for u in (A, M, C))
            if n == 48 and set(arm) <= set(T["T"]["INNER"]):
                panel[tuple(arm)] = observed, words
        assert len(panel) == 8
        blank, A_only, C_only, B_only, BC = (), (A,), (C,), (M,), (M, C)
        possible = separates(blank, C_only, panel)
        assert possible == {R, C}
        assert C not in separates(blank, A_only, panel)
        assert R not in separates(B_only, BC, panel)
        print(
            "reverse",
            rev,
            "80 joint forecasts. No single local rule meets the deadline.",
        )


if __name__ == "__main__":
    check()
