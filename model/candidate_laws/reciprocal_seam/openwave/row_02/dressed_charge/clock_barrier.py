"""Small switching frequencies from a symmetric charged barrier on a Level 4 path."""

from functools import cache
import json
from operator import index

import numpy as np

from . import native_arm as arm

Q = 1 << 180
PI_LO = 314159265358979323846264338327950288419716939937510
DEN = 10**50
HOLD = 115


@cache
def source(n, shift=0):
    """Raise the path potential for c edges, then lower it. Return both joint histories."""
    n, c = index(n), index(n)//2+index(shift)
    if not (2 <= n <= len(arm.fixed.PATH) and 1 <= c < n):
        raise ValueError("The chosen barrier does not fit the path")
    path = arm.fixed.PATH[:n]
    a, b = path[:2]
    arms = [()]*n
    arms[0] = (2669, 2666)
    if n > 2:
        arms[-1] = (arm.fixed.BRANCHES[n-1][:2] if n % 2 else arm.fixed.source(n)[1][-1])
    arms[1] = (2662, 3737, 3742, 3730)[:2 if n == 2 else 3+int(c == 1)]
    if 1 < c < n-1:
        arms[c] = arm.fixed.BRANCHES[c][:1]
    donors = arms[1]+(arms[c] if 1 < c < n-1 else ())
    targets = arms[0] if n == 2 else arms[0]+arms[-1][:1+int(c < n-1)]
    tree = (2685, 2682)+path, ((), (), *arms)
    closed = arm.fixed.shutters(*tree)
    edges = arm.fixed.links(*tree)
    start = dict.fromkeys(tree[0], 0)
    start.update(dict.fromkeys(sum(arms, ()), arm.U))
    start[b] = 6
    custody = [(a, 2682)]
    if n > 2:
        start[path[2]] = arm.U
        custody += arm.transpose((path[2], b, a, 2682, 2685))

    roots = {2685: (2685,)}
    for i, j in edges:
        roots[j] = roots[i]+(j,)
    moves = []
    for h, (i, j) in enumerate(zip(donors, targets, strict=True)):
        start[i] = 1+h % 3
        u, v = roots[i], roots[j]
        p = next(k for k in range(min(len(u), len(v))) if u[k] != v[k])
        moves += arm.transpose(u[p-1:][::-1]+v[p:])
    if [e for e in edges if {start[i] for i in e} == {0, 6}] != [(a, b)]:
        raise ValueError("Ambiguous strict entrance")

    # The two collars must supply the same normalized signs and stocks.
    terms = arm.repair_terms(0, 6)
    if len(terms) != 4 or {(t.collar, t.left, t.right, t.flux, 2*t.amplitude) for t in terms} != {
            ((h, -2), l, r, f, s) for h in range(2)
            for l, r, f, s in ((5, 4, -3, -1), (4, 5, 0, 1))}:
        raise ValueError("Unexpected strict column")
    records, ends, programs = [], [], []
    for k in (0, 1):
        word, f = start.copy(), dict.fromkeys(edges, 0)
        bridge = None if k else (a, b)
        commands = ((a, b), bridge, *custody, *moves, bridge)
        programs.append(commands)
        total = 0
        for step, edge in enumerate(commands):
            if edge:
                i, j = edge
                prior = f[i, j] if edge in f else -f[j, i]
                t = (next(t for t in terms if (t.right == arm.L) == k) if step == 0
                     else arm.swap_term(word[i], word[j], prior))
                word[i], word[j] = t.left, t.right
                if edge in f:
                    f[edge] = t.flux
                else:
                    f[j, i] = -t.flux
            if f != arm.cuts(edges, start, word):
                raise ValueError("Incorrect field write")
            total += sum(x*x for x in f.values())
        ends.append((word, f))
        records.append(total)

    word, f = ends[0]
    squares = []
    for k, i in enumerate(path):
        if (word[i] != arm.L or any(word[j] for j in path if j != i)
                or f != arm.cuts(edges, start, word) or k == 1 and (word, f) != ends[1]):
            raise ValueError("The two alternatives have distinct surroundings")
        for r, e in enumerate(edges[2:n+1]):
            if f[e] != 1+int(r < c)-3*int(r >= k):
                raise ValueError("Incorrect signed cut")
        squares.append(sum(x*x for x in f.values()))
        if k+1 < n:
            j = path[k+1]
            t = arm.swap_term(word[i], word[j], f[i, j])
            word[i], word[j], f[i, j] = t.left, t.right, t.flux
    if (records[0]-records[1] != 6 or
            any(x-squares[0] != 3*min(i, 2*c-i) for i, x in enumerate(squares))):
        raise ValueError("The charged barrier or the coherent launch changed")
    return dict(path=path, arms=arms, closures=closed, start=start, commands=programs,
                costs=records, squares=squares, donors=donors, targets=targets)


def diagonal(n, shift=0, gain=1):
    """Integer diagonal in 1/36 radians per comparison, dropping the endpoint field."""
    c = source(n, shift)["squares"]
    return tuple((x-c[0])//3+6*gain*(1+(0 < k < n-1)) for k, x in enumerate(c))


def below(diag, p, q, gain=1):
    """Count roots strictly below p/q by sign variations of leading minors."""
    prev, cur, last, neg = 0, 1, 1, 0
    scale = (6*gain*q)**2
    for a in diag:
        prev, cur = cur, (a*q-p)*cur-scale*prev
        if cur:
            neg += (cur < 0) != (last < 0)
            last = cur
    return neg


@cache
def levels(n, shift=0, gain=1):
    """Return left endpoints, width 1/Q for the first two or three scaled levels."""
    if gain not in (1, 2):
        raise ValueError("Only unit and doubled gains are calibrated")
    diag = diagonal(n, shift, gain)
    out = []
    for k in range(min(n, 3)):
        lo, hi, q = -128, 128, 1
        while True:
            if hi-lo == 1:
                if q == Q:
                    break
                lo, hi, q = 2*lo, 2*hi, 2*q
            mid = (lo+hi)//2
            if below(diag, mid, q, gain) > k:
                hi = mid
            else:
                lo = mid
        if below(diag, lo, Q, gain) != k or below(diag, hi, Q, gain) != k+1:
            raise ArithmeticError("An eigenvalue escaped its bracket")
        out.append(lo)
    return tuple(out)


def switching_time(n):
    """Prove the two local charge bounds and choose an integer clock delay."""
    if n < 17 or n % 2 == 0:
        raise ValueError("The half-path bounds apply to odd paths from 17")
    a, b, c = levels(n)
    # Left restriction of first odd mode. Enclose Q times each positive entry.
    diag = diagonal(n)
    low, high = [0, Q], [0, Q]
    for x in diag[:n//2-1]:
        if x*Q <= b+1:
            raise ArithmeticError("Half-path multiplier is not positive")
        prev, top = low[-2], high[-2]
        low.append((x*Q-b-1)*low[-1]//(6*Q)-top)
        high.append(-((b-x*Q)*high[-1]//(6*Q))-prev)
        if low[-1] <= 0 or high[-1] < low[-1]:
            raise ArithmeticError("Lost positivity on a half path")
    # Squared inner product with the positive two-site launch is over 4/5.
    if 5*(low[1]+low[2])**2 <= 8*sum(x*x for x in high):
        raise ArithmeticError("Insufficient launch contrast")
    gap = b-a
    if 125**2*(gap+1) >= c-a-1 or 18*(gap+1)*100000 >= 36*Q*12:
        raise ArithmeticError("Insufficient separation")
    # Directed bounds for pi and the two levels, even at very large delays.
    t = (36*Q*PI_LO+DEN*gap//2)//(DEN*gap)
    if not ((PI_LO+1-DEN//100000)*36*Q < t*(gap-1)*DEN
            and t*(gap+1)*DEN < (PI_LO+DEN//100000)*36*Q):
        raise ArithmeticError("The clock cannot resolve a half-period")
    return t


def grid():
    """Each gap lies within one unit of the integer numerator over 36Q."""
    out = []
    for n in range(2, 67):
        a, b, *_ = levels(n)
        row = dict(n=n, numerator=b-a, per_tick=(b-a)/(36*Q))
        if n % 2:
            x, y, _ = levels(n, gain=2)
            l, r, _ = levels(n, shift=1)
            row.update(double=y-x, shifted=r-l)
            if n >= 17:
                row["half_period"] = switching_time(n)
        out.append(row)
    return out


def counts():
    """Short-path trial banks. Columns report left, centre or right, retaining all."""
    n = 17
    t = switching_time(n)
    rng = np.random.default_rng(2026120113)
    panels = {}
    for case, shift, gain, wait in (("normal", 0, 1, HOLD), ("early", 0, 1, 0),
                                    ("double", 0, 2, HOLD), ("plus", 1, 1, HOLD),
                                    ("minus", -1, 1, HOLD)):
        plan = source(n, shift)
        phase = np.array(plan["costs"])+wait*np.array(plan["squares"][:2])
        v = np.exp(-1j*phase/108)*[-1, 1]/np.sqrt(2)
        hop = np.diag(np.full(n-1, -6*gain), 1)
        e, u = np.linalg.eigh((hop+hop.T+np.diag(diagonal(n, shift, gain)))/36)
        out = (np.exp(-1j*np.outer([t, 2*t], e))*(u[:2].T@v))@u.T
        p = np.add.reduceat(abs(out)**2, [0, n//2, n//2+1], axis=1)
        np.testing.assert_allclose(p.sum(axis=1), 1, rtol=0, atol=1e-12)
        panels[case] = rng.multinomial(32768, p).tolist()
    return panels


if __name__ == "__main__":
    print(json.dumps(dict(journal_sha256=arm.fixed.fork.JOURNAL_SHA, denominator=36*Q,
                          gaps=grid(), counts=counts()), indent=2, allow_nan=False))
