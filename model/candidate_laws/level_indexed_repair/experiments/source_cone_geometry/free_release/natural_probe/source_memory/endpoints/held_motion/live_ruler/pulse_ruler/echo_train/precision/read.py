"""Prove the causal clock bracket from individual signed issue and receipt pairs."""

from bisect import bisect_left
from collections import Counter
from fractions import Fraction as Q
from itertools import groupby, pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
load = BASE["load"]
payments = BASE["payments"]


def clocks(books, chart, home):
    page = books[home]
    live = [3 + i for i, u in enumerate(chart[home][1]) if u in chart]
    assert live
    # Local clock payments run in every incoming sweep, including when the
    # mirror is silent. No scheduler position is used to date a receipt.
    groups = groupby(enumerate(page), key=lambda j: j[1] % 8 >= 3)
    end = []
    for incoming, group in groups:
        events = list(group)
        op = [w % 8 for _, w in events]
        if incoming:
            assert op == live
            end.append(events[-1][0])
        else:
            assert sorted(op) == [0, 1, 2]
    pilot = chart[home][1][live[-1] - 3]
    return end, pilot


def receipt_ticks(tape, landed, ends):
    labels = []
    closings = []
    for receipt in landed:
        i = bisect_left(ends, receipt)
        last = ends[i]
        assert all(w % 8 >= 3 for w in tape[receipt : last + 1])
        labels.append(i + 1)
        closings.append(last)
    return labels, closings


def read(shot, chart, n):
    a, b = shot["path"]
    books = {int(h): bytes.fromhex(raw) for h, raw in shot["words"].items()}
    paired = {}
    for sender, tx in books.items():
        for port, dest in enumerate(chart[sender][0]):
            if dest not in books:
                continue
            lane = 3 + chart[dest][1].index(sender)
            sent = payments(tx, port)
            landed = payments(books[dest], lane)
            for s, r in zip(sent, landed, strict=True):
                assert tx[s] // 8 == books[dest][r] // 8
                paired[dest, r] = (sender, s)

    def channel(u, v, mask):
        emit = payments(books[u], chart[u][0].index(v), mask)
        hear = payments(books[v], 3 + chart[v][1].index(u), mask)
        assert [(u, s) for s in emit] == [paired[v, r] for r in hear]
        return emit, hear

    on = shot["mode"]
    cmd, q = channel(a, b, 8)
    reply, ack = channel(b, a, 16)
    m = 3 if on == "break" else n
    assert len(ack) == len(reply) == m and len(q) == len(cmd) == m + int(on == "break")
    a_end, pa = clocks(books, chart, a)
    b_end, pb = clocks(books, chart, b)
    assert all((a, j) in paired for j in a_end) and all((b, j) in paired for j in b_end)
    A, a_mark = receipt_ticks(books[a], ack, a_end)
    B, b_mark = receipt_ticks(books[b], q, b_end)
    # Strict local steps plus the two signed transports prove A[j-1]<B[j]<A[j].
    assert all(lo < issue for lo, issue in zip(a_mark, cmd[1:]))
    assert all(
        query <= closing < answer for query, closing, answer in zip(q, b_mark, reply)
    )
    assert all(answer <= closing for answer, closing in zip(ack, a_mark, strict=True))
    assert all(ask < answer for ask, answer in zip(cmd, ack))
    assert all(answer < query for answer, query in zip(reply, q[1:]))
    turns = payments(books[b], chart[b][0].index(a))
    waits = [bisect_left(turns, s) - bisect_left(turns, r) for r, s in zip(q, reply)]
    assert set(waits) == {int(on == "wait")}
    stride = 1 + int(on == "wait")
    assert {v - u for u, v in pairwise(A)} == {stride}
    assert {v - u for u, v in pairwise(B)} == {stride}
    if on == "break":
        assert min(len(a_end) - A[-1], len(b_end) - B[-1]) >= n - 3
        return None
    # For j=2,...,N, A's radar dates are midpoint dates, and B has
    # independently confirmed its elapsed local count between the same events.
    mids = [Q(u + v, 2) for u, v in pairwise(A)]
    span = B[-1] - B[1]
    assert span == stride * (n - 2) and mids[-1] - mids[0] == span
    bound = (Q(A[-2] - A[1], span), Q(A[-1] - A[0], span))
    assert bound == (Q(n - 3, n - 2), Q(n - 1, n - 2))
    assert all(
        Q(y - x) == v - u
        for (x, y), (u, v) in zip(pairwise(B[1:]), pairwise(mids), strict=True)
    )
    return (bound, span, stride, pa == b, pb == a)


def main():
    archives = [
        HERE / f"echo-{level}-{n}.json.gz" for n in (257, 1025) for level in (2, 202)
    ]
    for raw in archives:
        _, level, count = raw.stem.split(".")[0].split("-")
        n = int(count)
        archive = load(raw)
        chart = {int(h): v for h, v in archive["chart"].items()}
        observed = []
        all_count = 0
        for name, group in archive["cases"].items():
            cases = group["pulses"]
            assert len(cases) == (6 if n == 257 else 1)
            if level == "202":
                assert len(group["homes"]) == 4
            by_mode = {}
            for shot in cases:
                result = read(shot, chart, n)
                expected = 3 * (n * (1 + int(shot["mode"] == "wait")) + 5)
                assert set(shot["fund"].values()) == {expected}
                by_mode[tuple(shot["path"]), shot["mode"]] = shot["fund"]
                all_count += 1
                if result is not None:
                    assert result[-2:] == (False, False)
                    observed.append(result)
            if n == 257:
                for route, mode in by_mode:
                    assert by_mode[route, mode] == by_mode[route[::-1], mode]
                    assert by_mode[route, "on"] == by_mode[route, "break"]
        print(
            f"Level {level}, N={n}: {len(observed)} complete trains, {all_count - len(observed)} withdrawals;",
            n * len(observed),
            "matched returns.",
            flush=True,
        )
        print(
            "Bounds, elapsed mirror pilot periods, stride, clock doors on optical route:",
            Counter(observed),
            flush=True,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
