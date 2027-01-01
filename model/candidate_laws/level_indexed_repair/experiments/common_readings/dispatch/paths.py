"""Recover the dispatch after each first qualifying receipt on the two legs."""
from bisect import bisect_left
from collections import Counter
import ctypes as C
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from journals import PARTNERS


class Paths:
    def __init__(self, books, opening):
        with TemporaryDirectory() as tmp:
            so = Path(tmp) / 'paths.so'
            subprocess.run(['cc', '-std=c11', '-O3', '-Wall', '-Wextra', '-Werror',
                            '-fPIC', '-shared', str(Path(__file__).with_suffix('.c')),
                            '-o', str(so)], check=True)
            self.lib = C.CDLL(str(so))
        i = C.c_int
        p = np.ctypeslib.ndpointer(dtype=np.int32, ndim=1, flags='C_CONTIGUOUS')
        self.lib.arrange.argtypes = [i, p, p, p]
        self.lib.mark.argtypes = [i, p, p, i, i, p]
        self.lib.mark.restype = None
        n = opening.sink
        start = np.ones(n + 1, dtype=np.int64)
        start[0] = 0
        for u, book in books.items():
            start[u+1] += len(book.slots)
        start = np.cumsum(start)
        assert start[-1] < 2**31
        start = start.astype(np.int32)
        self.start = start.tolist()
        self.priority = opening.priority.tolist()
        self.slots = {u: memoryview(book.slots) for u, book in books.items()}
        self.issuer = np.full(start[-1], -1, np.int32)
        for u, book in books.items():
            for v, sends in book.outgoing.items():
                receipts = books[v].incoming[u]
                assert len(receipts) == len(sends)
                self.issuer[start[v] + receipts] = start[u] + sends
        self.issuer[start[:-1]] = 0
        assert 0 <= self.issuer.min() <= self.issuer.max() < start[-1]
        self.order = np.empty(start[-1]-n, np.int32)
        assert self.lib.arrange(n, start, self.issuer, self.order) == len(self.order)
        self.paid = memoryview(self.issuer)

    def marks(self, origin):
        out = np.zeros_like(self.issuer)
        self.lib.mark(len(self.order), self.issuer, self.order, self.start[origin],
                      self.start[origin+1], out)
        return memoryview(out)

    def row(self, labels, u):
        return labels[self.start[u]+1:self.start[u+1]]

    def trace(self, labels, origin, threshold, v, j):
        steps = []
        while v != origin:
            q = self.start[v]+j
            assert j > 0 and labels[q-1] < threshold <= labels[q]
            u = self.priority[v][self.slots[v][j-1]]
            sent = self.paid[q] - self.start[u]
            first = bisect_left(labels, threshold, self.start[u]+1, self.paid[q]+1)
            assert first <= self.paid[q] and labels[first] >= threshold
            got = first - self.start[u]
            steps.append((u, got, sent, v, j))
            v, j = u, got
        assert j == threshold
        return steps[::-1]


def audit(paths, front, launch, refs):
    a = paths.marks(0)
    held, totals, controls = {}, {}, []
    for u, columns in refs.items():
        report = paths.marks(u)
        for v, values in columns.items():
            assert list(values) == list(paths.row(report, v))
    for partner in PARTNERS:
        b = paths.marks(partner)
        inbound = paths.row(b, 0)
        outbound = paths.row(a, partner)
        assert list(inbound) == front[partner][0] and list(outbound) == front[partner][1]
        waits, turns, lengths = Counter(), Counter(), Counter()
        late, edge, completed, different = 0, 0, 0, 0
        actual_wait = Counter()
        for s in range(61, 3400):
            m = bisect_left(outbound, s)+1
            j = bisect_left(inbound, m)+1
            assert m <= len(outbound) and j <= len(inbound)
            if j > 3399:
                late += 1
                continue
            outward = paths.trace(a, 0, s, partner, m)
            back = paths.trace(b, partner, m, 0, j)
            # The first crossing at a receiver may carry a *newer* mark.
            # Trace its exact provenance separately, charging the difference
            # between requested and exported marks to the originating book.
            def exact(steps, labels, source, start, u, k):
                actual = labels[paths.start[u]+k]
                if actual == start:
                    return steps
                hops = paths.trace(labels, source, actual, u, k)
                h, credit, paid, v, j2 = hops[0]
                assert h == source and credit == actual > start
                return [(h, start, paid, v, j2)] + hops[1:]

            route = outward + back
            carried = (exact(outward, a, 0, s, partner, m)
                       + exact(back, b, partner, m, 0, j))
            different += int(carried != route)
            for u, received, paid, _, _ in carried:
                assert 1 <= received <= paid < len(paths.slots[u])
                actual_wait[paid-received] += 1
            if s == launch:
                held[partner] = route
            if partner == 7 and len(route) != 2:
                controls.append([s, j, len(route)])
            completed += 1
            turns[back[0][2]-m] += 1
            lengths[len(route)] += 1
            for u, received, paid, _, _ in route:
                assert 1 <= received <= paid <= len(paths.slots[u])
                waits[paid-received] += 1
                edge += int(paid == len(paths.slots[u]))
        totals[partner] = dict(calls=completed, beyond_window=late, hops=dict(lengths),
                               payload_wait=dict(actual_wait), different_path=different,
                               intervening=dict(waits), turnaround=dict(turns), final_credit=edge)
    return totals, held, controls
