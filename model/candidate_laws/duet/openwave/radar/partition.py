"""What additive prices do observer clock payments identify on the L0 sphere?"""

import json
from math import log1p

from flint import fmpz_mat
import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ..flight.residue import oriented
from . import erasure


def start(g, a, b, t):
    load = np.ones(20, dtype=int)
    load[a] += t
    load[b] -= t
    x = law.ExponentialRepair(load, *g)
    x.hands[:] = np.eye(5)[4]
    return x


def half(x, a, b):
    op = event(x, sorted((a, b)), int(a > b), "reserve")
    rec, _ = x.compare(op, Branch([0, 0]))
    assert rec["outcome"] == "transferred"


def rates(x, actors):
    return np.array([erasure.rate(x, h) for h in actors])


def chain(g, k, C):
    nxt = {}
    for edge in np.flatnonzero(C[:, k]):
        h, j = map(int, g[0].pair[edge])
        if C[edge, k] < 0:
            h, j = j, h
        nxt[h] = j
    h = min(nxt)
    out = []
    for _ in range(5):
        out.append((h, nxt[h]))
        h = nxt[h]
    assert h == min(nxt) and len(set(out)) == 5
    return out


def site(i, t):
    return 2 * i + int(t < 0)


def edge(k, z):
    return 40 + 4 * k + (-2, -1, 1, 2).index(z)


def rank(a):
    return fmpz_mat(np.asarray(a, dtype=int).tolist()).rank()


def endpoints(pairs, records):
    # Replace each edge column by two shares and impose the stronger control
    # of unchanged inventory differences at every individual endpoint.
    table = np.zeros((280, 20), dtype=int)
    for h in range(20):
        table[site(h, 1), h] = 1
        table[site(h, -1), h] = -1
    allowed = {-2, -1, 0, 1, 2}  # twice the shift, bounded by nonnegative home price
    for k, (i, j) in enumerate(pairs):
        for z in (-2, -1, 1, 2):
            col = edge(k, z)
            for h, d in ((i, 1), (j, -1)):
                table[col if d == 1 else col + 120, h] = -d * z
                allowed = {c for c in allowed if z * z - c * d * z >= 0}
    assert allowed == {-1, 0, 1}
    rows = []
    for row, _ in records:
        part = np.zeros((20, 280), dtype=int)
        for col in np.flatnonzero(row):
            if col < 40:
                part[col // 2, col] = row[col]
            else:
                i, j = pairs[(col - 40) // 4]
                part[i, col] = part[j, col + 120] = row[col]
        assert not (part @ table).any()
        rows.extend(r for r in part if r.any())
    assert rank(rows) == 260 and rank(table) == 20
    return len(allowed) ** 20


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    g = law.graph()
    pairs = g[0].pair.tolist()
    a, b = pairs[0]
    x = start(g, a, b, 1)
    first = rates(x, (a, b))
    half(x, a, b)
    second = rates(x, (a, b))
    floor = [min(first), min(second)]
    slope = 2 * np.log(first / second)
    beta = slope[1]
    assert beta > 0 and abs(sum(slope)) < 1e-13
    obs = []
    held = []
    changed = []
    rounding = []
    blank = np.zeros(160, dtype=int)

    def payment(x, op, seq, expected, row, fit):
        people = x.actors(op)
        before = rates(x, people)
        rec, replies = x.compare(op, Branch(seq))
        assert rec["outcome"] == expected
        assert all(r["probabilities"][i] > 0 for i, r in zip(seq, replies, strict=True))
        assert min(np.linalg.norm(x.hands[h, 3:]) for h in people) > 1 - 1e-12
        after = rates(x, people)
        floor.extend([min(before), min(after)])
        # A debit raises the next ready probability on a sharp upper hand.
        bills = np.log(after / before) / beta
        cost = round(sum(bills))
        rounding.append(float(abs(cost - sum(bills))))
        assert rounding[-1] < 1e-11
        (obs if fit else held).append((row, cost))
        return before, bills

    # Traverse each oriented pentagon twice. Count the edge writing by crossings.
    C = oriented(g[2])
    for f in range(12):
        path = chain(g, f, C)
        partner = next(h for h in range(20) if h not in dict(path))
        for t in (1, -1):
            x = start(g, path[0][0], partner, t)
            writing = [0] * 30
            decrease = []
            for lap in (1, 2):
                undo = blank.copy()
                for h, j in path:
                    index = pairs.index(sorted((h, j)))
                    z = writing[index]
                    v = z - t * (1 if h < j else -1)
                    assert abs(v) == lap
                    row = blank.copy()
                    row[site(h, t)] -= 1
                    row[site(j, t)] += 1
                    if z:
                        row[edge(index, z)] -= 1
                    row[edge(index, v)] += 1
                    writing[index] = v
                    undo -= row
                    op = law.Opportunity("load", index, int((h > j) != (t < 0)))
                    payment(x, op, [0, 0, 0, 4], "odd", row, t > 0)
                decrease.append(undo)
            for row in reversed(decrease):
                payment(
                    x, law.Opportunity("face", f, 0), [0] * 5, "released", row, False
                )

    seen = set()
    for k, (a, b) in enumerate(pairs):
        for h, j in ((a, b), (b, a)):
            x = start(g, h, j, 1)
            row = blank.copy()
            row[site(h, 1)] = row[site(j, -1)] = -1
            row[edge(k, -1 if h < j else 1)] = 1
            base, bill = payment(
                x,
                law.Opportunity("load", k, 0),
                [0, 0, 0, 0, 4, 4],
                "strict",
                row,
                j not in seen,
            )
            seen.add(j)
            assert np.max(abs(bill + 0.5)) < 1e-12
            # Real extra transfer from the former vacancy to the former double.
            half(x, j, h)
            contrast = np.log(rates(x, (a, b)) / base) / beta
            assert abs(sum(contrast) - sum(bill)) < 1e-12
            shifted = contrast[0 if h < j else 1]
            assert abs(shifted + 1) < 1e-12
            changed.append(round(-2 * shifted))
    assert len(seen) == 20 and len(changed) == 60

    # Solve by uniqueness modulo an explicit nullspace, over the integers.
    x0 = np.ones(160, dtype=int)
    family = np.zeros((160, 20), dtype=int)
    even = []
    for h in range(20):
        family[site(h, 1), h] = 1
        family[site(h, -1), h] = -1
    for k, (a, b) in enumerate(pairs):
        for z in (-2, -1, 1, 2):
            i = edge(k, z)
            x0[i] = z * z
            family[i, a] = -z
            family[i, b] = z
        row = blank.copy()
        row[edge(k, 1)] = 1
        row[edge(k, -1)] = -1
        even.append(row)

    A = np.array([r for r, _ in obs])
    assert A.shape == (140, 160) and rank(A) == 140 and rank(family) == 20
    assert len(held) == 208
    for r, y in obs + held:
        assert r @ x0 == y and not (r @ family).any()
    fixed = np.vstack([A, even])
    assert rank(fixed) == 159
    # One independent allocation would suffice once the link prices are even.
    single = blank.copy()
    single[site(0, 1)] = 1
    assert rank(np.vstack([fixed, single])) == 160
    # Exhibit budgets with nonuniform offsets, still nonnegative and distinct.
    alternate = 4 * x0 + family @ np.array([(-1) ** i for i in range(20)])
    assert min(alternate) > 0 and min(alternate[:40]) == 3 and max(alternate[:40]) == 5
    assert all(r @ alternate == 4 * y for r, y in held + obs)
    # Changing an edge price alone has an observable consequence.
    wrong = x0.copy()
    wrong[edge(0, 1)] += 1
    missed = sum(int(r @ wrong != y) for r, y in held)
    assert missed > 0
    count = endpoints(pairs, obs + held)
    # Sufficient absolute precision on conditional probabilities. No samples drawn.
    L = -log1p(-1e-5 / min(floor))
    largest = max(abs(y) for _, y in obs + held)
    assert largest == 15 and 4 * L < beta
    error = (10 * L + 4 * L * (largest + max(rounding))) / (beta - 4 * L) + max(
        rounding
    )
    assert error < 0.25
    return dict(
        error=float(error),
        floor=float(min(floor)),
        allocations=count,
        roundoff=max(rounding),
        slope=float(beta),
        measurements=len(obs),
        withheld=len(held),
        dimension=160 - rank(A),
        even_dimension=160 - rank(fixed),
        moved_halves=len(changed),
        wrong_edges=missed,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
