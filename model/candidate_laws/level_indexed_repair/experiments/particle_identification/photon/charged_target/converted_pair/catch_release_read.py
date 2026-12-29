"""Read the common one-grant challenge at the settled optical X or N capture.

Local signed comparisons use two copies of the same launch, with the parked
work paid at X or N. The post-first-payout increment at L uses its measured
one-unit holding change with its door fixed. More distant levels in a possible
integer lift are mathematical extensions, not new measured outlet gains.
"""

from collections import Counter, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPEN = run_path(str(HERE / "opened_x_read.py"))
load, peers, X, N, D = (OPEN[k] for k in ("load", "peers", "X", "N", "D"))
L, R = OPEN["NX"]
VAL = OPEN["BASE"]["value"]
SITES = (*OPEN["CORE"], *sorted(OPEN["OUT"]))


def compatible(pooled):
    ternary = run_path(str(HERE.parents[2] / "charge/read.py"))
    q, offsets = ternary["calibrate"](load(ternary["HERE"] / "books.json.gz"))
    assert peers(X) == (L, D, R) and (q.get(L, 0), q.get(R, 0)) == (0, 1)
    assert pooled[L] == pooled[R] == -4
    assert (pooled[L] % 3, pooled[R] % 3) != (0, 1)

    def lift(n):
        # Necessity: the L gain is an integer divisible by 3, R is its
        # complement to −8. Check sufficiency on the affine basis n=0,1.
        h = pooled | {L: 3 * n, R: -8 - 3 * n}
        assert set(h) == set(SITES)
        for u in SITES:
            assert h[u].denominator == 1 and h[u] % 3 == q.get(u, 0)
        for u in OPEN["CORE"]:
            assert 3 * h[u] == sum(h[v] for v in peers(u))
            assert [VAL(u, (0, k), h) % 3 for k in range(3)] == list(
                offsets.get(u, (0, 0, 0))
            )
        # The nine held outlets have exterior neighbours whose *absolute*
        # gains the experiment did not determine. Complete one extra collar
        # consistently: eliminate a neighbour private to each remaining row,
        # then back-substitute an integral lift with its prescribed residue.
        far = {v for u in OPEN["OUT"] for v in peers(u) if v not in h}
        ext = h | {v: q.get(v, 0) for v in far}
        waiting = set(OPEN["OUT"])
        rows = []
        while waiting:
            frequency = Counter(v for u in waiting for v in peers(u) if v in far)
            owner, pivot = next(
                (u, v) for u in sorted(waiting) for v in peers(u) if frequency[v] == 1
            )
            rows.append((owner, pivot))
            waiting.remove(owner)
        for u, v in reversed(rows):
            correction = 3 * ext[u] - sum(ext[w] for w in peers(u))
            assert correction % 3 == 0
            ext[v] += correction
        for u in SITES:
            assert 3 * ext[u] == sum(ext[v] for v in peers(u))
            assert [VAL(u, (0, k), ext) % 3 for k in range(3)] == list(
                offsets.get(u, (0, 0, 0))
            )
        return h

    a, b = lift(0), lift(1)
    assert all((b[u] - a[u]) % 3 == 0 for u in SITES)
    best = lift(-1)
    assert (best[L], best[R]) == (-3, -5)
    assert max(abs(best[L]), abs(best[R])) == 5
    # n≥0 gives |R|≥8; n≤−2 gives |L|≥6. Thus only n=−1 attains 5.
    assert a[R] == -8 and b[R] - a[R] == -3 and lift(-2)[L] == -6 and b[L] - a[L] == 3
    # X and L both carry the protected residue zero. The nonzero real
    # magnitude on this contact requires the chosen integer lift.
    assert q.get(X, 0) == q.get(L, 0) == 0
    return best, a


def walk(suffix):
    """Consume sender and recipient books in local order along the sole free unit."""
    queues = {int(u): deque(bytes.fromhex(w)) for u, w in suffix.items()}
    if not queues:
        return []
    path = [X]
    while queues[path[-1]]:
        u = path[-1]
        k = queues[u].popleft()
        assert k in range(3)
        v = peers(u)[k]
        assert queues[v].popleft() == OPEN["SLOT"](u, v)
        path.append(v)
    assert not any(queues.values())
    return path


def clock_delta(path):
    credits = Counter(path[1:])
    debits = Counter(path[:-1])
    return (credits[X], debits[X], credits[L], debits[L])


def totals(before, inc):
    return [a + b for a, b in zip(before, inc, strict=True)]


def verify(data):
    previous = load(HERE / "opened_x.json.gz")
    opened = previous["flights"]
    h = OPEN["calibrate"](previous["settings"])
    OPEN["flights"](opened, h)
    best, stationary = compatible(h)
    assert set(data) == {"rows"} and data["rows"].keys() == opened.keys()
    comparisons = {}
    routes = {}
    for key, row in data["rows"].items():
        sense, case, dest = key.split("/")
        target = int(dest)
        live = case != "blank" and target == X
        ref = opened[key]
        assert set(row) == {
            "before",
            "admitted",
            "first",
            "clear",
            "ticket",
            "suffix",
            "counts",
            "clocks",
        }
        assert row["before"] == {str(u): ref["clear"][str(u)] for u in (X, L)}
        states = {
            k: OPEN["PRICED"](row[k], (X, L))
            for k in ("before", "admitted", "first", "clear")
        }
        before, admitted, first, clear = states.values()
        assert before[X] == (int(live), 0) and admitted == before | {
            X: (1 + int(live), 0)
        }
        path = walk(row["suffix"])
        if live:
            assert path[:2] == [X, L] and row["ticket"] == OPEN["ticket"](X, L)
            assert first == OPEN["payment"](admitted, X, L)
            assert len(path) - 1 == (10 if case == "flight" else 13)
            assert path[-1] == (32676879 if case == "flight" else 32676982)
        else:
            assert not path and row["ticket"] is None and admitted == first == clear
        n = max(0, len(path) - 1)
        initial = ref["counts"][-1]
        assert row["counts"] == [totals(initial, (m, m)) for m in (0, 0, int(live), n)]
        parked_clocks = [int(live), 0, 0, 0]
        assert row["clocks"] == [
            totals(parked_clocks, clock_delta(p)) for p in ([], [], path[:2], path)
        ]
        # Independent check of the final two local prices from the ordered walk.
        expected = admitted.copy()
        for u, v in zip(path, path[1:]):
            if u in expected:
                stock, door = expected[u]
                assert stock >= 2 and peers(u)[door] == v
                expected[u] = (stock - 1, (door + 1) % 3)
            if v in expected:
                stock, door = expected[v]
                expected[v] = (stock + 1, door)
        assert expected == clear
        comparisons[sense, case, target] = states
        assert routes.setdefault((case, target), path) == path
    for sense in ("-1", "1"):
        for case in ("flight", "last", "blank"):
            filled = comparisons[sense, case, X]
            empty = comparisons[sense, case, N]
            for key in ("before", "admitted"):
                assert filled[key][L] == empty[key][L]
            live = case != "blank"
            for scale, expected in (
                (h, (1, -4)),
                (best, (0, -3)),
                (stationary, (-3, 0)),
            ):
                # Compute the actual full-minus-diverted signed balance at
                # each cut. The L door agrees across this pair at the first
                # issue; its unknown additive door constant drops out.
                for key in ("before", "admitted", "first"):
                    a, b = filled[key], empty[key]
                    x = VAL(X, a[X], scale) - VAL(X, b[X], scale)
                    assert a[L][1] == b[L][1]
                    outer = scale[L] * (a[L][0] - b[L][0])
                    want = expected if key == "first" else (-3, 0)
                    assert (x, outer) == tuple(int(live) * v for v in want)
    long, short = routes["flight", X], routes["last", X]
    assert long[:10] == short[:10]
    assert long[9:] == [32676874, 32676879]
    assert short[9:11] == [32676874, OPEN["B"]]
    return routes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(load(HERE / "catch_release.json.gz"))
    print(
        "The common X grant pays L after capture at X; diverted and dark copies make no payment."
    )
    print(
        "Matched first-step differences at (X,L) are (+1,−4) pooled and (0,−3) under the smallest protected integer lift."
    )
