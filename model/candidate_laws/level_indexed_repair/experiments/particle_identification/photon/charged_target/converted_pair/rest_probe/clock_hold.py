"""Time the optical X catch using B's ordinary paid receipts and an actual return to X."""

from collections import deque
from pathlib import Path
from runpy import run_path
import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "acquire.py"))
OPTICS, X, R, L, D, B = (
    BASE["OPTICS"],
    BASE["X"],
    BASE["R"],
    BASE["L"],
    BASE["D"],
    BASE["OPTICS"]["B"],
)
T = 32676884
FAR = 32676979
F = 32676874
N = BASE["N"]
WATCH = (D, X, R, L)


def path(start, end, ids, donor):
    # Each grant here begins at clearance. Pair every issue, in order, with
    # the receiver identified by the physical chart and local priority.
    changed = np.flatnonzero(end.credit + end.debit != start.credit + start.debit)
    peers = OPTICS["LAB"]["peers"]
    inverse = {i: u for u, i in ids.items()}
    records = {
        inverse[i]: deque(
            end.words(i)[int(start.credit[i] + start.debit[i]) :].tobytes()
        )
        for i in changed
    }
    walk = [donor]
    while records.get(walk[-1]):
        u = walk[-1]
        j = records[u].popleft()
        assert j in range(3)
        v = peers(u)[j]
        walk.append(v)
        if end.a.near[ids[u], j] == end.a.sink:
            assert end.stock[end.a.sink] - start.stock[start.a.sink] == 1
            break
        k = records[v].popleft()
        assert k in range(3, 6) and end.a.priority[ids[v], k - 3] == ids[u]
    assert not any(records.values())
    return walk


def trials(width, sense, exit_site):
    peers = OPTICS["LAB"]["peers"]
    rest, ids = OPTICS["flight"](
        width, sense, "flight", X, assay=False, x_door=peers(X).index(exit_site)
    )
    assert int(rest.debit.sum()) == {1: 5167, -1: 5169}[sense]
    assert rest.words(ids[X]).tobytes() == bytes(
        [3 + list(rest.a.priority[ids[X]]).index(ids[D])]
    )
    assert rest.words(ids[D])[-1] == peers(D).index(X) and int(rest.stock[ids[X]]) == 1
    marker = BASE["finish"](rest, ids, [D])
    open_path = path(rest, marker, ids, D)
    assert open_path == [D, B, F, 32676879]
    start = int(marker.credit[ids[B]])
    results = []
    shared_history = None
    for lead, tail in [*((k, T) for k in range(6)), (0, FAR)]:
        bank = marker
        credits = []
        for j in range(1, 25):
            donor = B if j <= lead else tail
            after = BASE["finish"](bank, ids, [donor])
            route = path(bank, after, ids, donor)
            if X in route:
                at = route.index(X)
                # B's last issue triggers D's next issue into X. R has had
                # no earlier receipt. X's first post-capture receipt is the close.
                assert route[at - 2 : at + 1] == [B, D, X]
                assert R not in route[:at]
                credits.extend(u for u, v in zip(route[:at], route[1:at]) if v == B)
                assert route[at + 1] == exit_site
                # Last clearance may continue elsewhere. Read the whole local
                # book through X's issue and the selected exit's matching credit.
                # 'path' verified every byte in this clearance at both ends.
                lengths = {u: len(bank.words(ids[u])) for u in WATCH}
                for payer, recipient in zip(route[: at + 1], route[1 : at + 2]):
                    for u in (payer, recipient):
                        if u in lengths:
                            lengths[u] += 1
                local = {
                    u: after.words(ids[u])[:n].tobytes() for u, n in lengths.items()
                }
                if shared_history is None:
                    shared_history = local
                assert local == shared_history
                for u, events in {
                    D: [(B, D), (D, N), (B, D), (D, X)],
                    X: [(D, X), (X, exit_site)],
                    R: [(X, R)] if exit_site == R else [],
                    L: [(X, L)] if exit_site == L else [],
                }.items():
                    words = [
                        peers(u).index(v)
                        if u == a
                        else 3 + list(after.a.priority[ids[u]]).index(ids[a])
                        for a, v in events
                    ]
                    assert local[u] == marker.words(ids[u]).tobytes() + bytes(words)
                results.append(
                    (
                        (lead, tail),
                        j,
                        start,
                        start + len(credits),
                        tuple(credits),
                        route[max(at - 3, 0) : at + 2],
                    )
                )
                break
            assert R not in route
            assert after.words(ids[X]).tobytes() == rest.words(ids[X]).tobytes()
            assert after.words(ids[R]).tobytes() == rest.words(ids[R]).tobytes()
            credits.extend(u for u, v in zip(route, route[1:]) if v == B)
            bank = after
        else:
            raise AssertionError("No verified closing contact")
    assert [last - first for _, _, first, last, _, _ in results] == [
        5,
        4,
        3,
        2,
        1,
        0,
        5,
    ]
    assert [count for _, count, _, _, _, _ in results] == [7, 7, 7, 6, 5, 5, 12]
    assert all(first == 3 for _, _, first, _, _, _ in results)
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    lines = []
    for sense in (-1, 1):
        for exit_site in (R, L):
            results = trials(3, sense, exit_site)
            assert results == trials(4, sense, exit_site)
            for donor, grants, first, last, payers, closing in results:
                lines.append(
                    " ".join(
                        map(
                            str,
                            (
                                sense,
                                exit_site,
                                donor,
                                grants,
                                first,
                                last,
                                payers,
                                closing,
                            ),
                        )
                    )
                )
    raw = "\n".join(lines) + "\n"
    assert raw == (HERE / "clock_readings.txt").read_text()
    print(raw, end="")
