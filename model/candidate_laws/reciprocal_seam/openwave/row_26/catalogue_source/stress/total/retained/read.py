"""Retain the opening order once, then let the field run for any finite wait."""

from fractions import Fraction as Q
import argparse
from hashlib import sha256
import json
from pathlib import Path

from sympy import Matrix, zeros
from .. import read as r
from ....route import paths

HERE = Path(__file__).resolve().parent
FACE = {77348: -5, 77458: 29, 77352: -30}


def copy():
    # Each term retains the charged write, the private collar and the new flag.
    def odd(keep):
        words = {}
        for t in r.repair_terms(6, 0):
            key = (t.left, t.right, t.flux, t.collar, int(keep and t.left == 4))
            words[key] = Q(t.amplitude)
        assert len(words) == 4
        parity = Q(0)
        for (a, b, f, c, z), p in words.items():
            t = r.swap_term(a, b, f)
            parity += p * words.get((t.left, t.right, t.flux, c, z), 0)
        return (1 - parity) / 2, [
            sum(v * v for k, v in words.items() if k[-1] == b) for b in (0, 1)
        ]

    before, blank = odd(False)
    after, flag = odd(True)
    assert (before, after) == (1, Q(1, 2)) and blank == [1, 0] and flag == [Q(1, 2)] * 2
    return dict(
        odd_before=str(before), odd_after=str(after), pointer=list(map(str, flag))
    )


def gradients():
    db = json.loads((r.price.HERE / "sample.json").read_bytes())[1]
    ids, lo, hi, lap = r.price.chart(db, 5)

    def solve(charge):
        q = Matrix([charge.get(i, 0) for i in ids])
        x = lo * q
        zero = zeros(lap.rows - len(ids), 1)
        assert x == hi * q and lap * x.col_join(zero) == q.col_join(zero)
        return dict(zip(ids, map(Q, x), strict=True))

    L, M, H = r.MATCHED
    g = solve({i: int(i in H) - int(i in L) for i in ids})
    d = solve({r.A: 1, r.B: -1})
    keys = {i: k for i, k, *_ in db}
    edges = {
        tuple(sorted((k, keys[j])))
        for _, k, peers, _, mask, _ in db
        for j, t in zip(peers, mask, strict=True)
        if t != 3 and j in keys
    }

    def diff(u):
        return {e: u.get(e[0], 0) - u.get(e[1], 0) for e in sorted(edges)}

    return diff(g), diff(d)


def certificate(d):
    pp = next(
        k for k in r.price.send.m.source_data()[1] if k["ids"][:2] == [77348, 77458]
    )

    def b(i):
        return Q(FACE.get(pp["ids"][i], 0), 204) if i >= 0 else Q(0)

    norm = sum(b(i) ** 2 * Q(n, 6) for i, n in enumerate(pp["corners"]))
    assert norm == Q(883, 20808)
    seen = set()
    for t, a, c in zip(pp["taps"], pp["left"], pp["right"], strict=True):
        i, j = t[0], t[3]
        key = tuple(sorted((i, j)))
        grad = d.get(key, 0) * (1 if i < j else -1)
        assert b(a) - b(c) + grad == int((i, j) == (r.A, r.B))
        seen.add(key)
    assert {k for k, v in d.items() if v} <= seen
    return norm


def tours(d):
    pp = next(
        k for k in r.price.send.m.source_data()[1] if k["ids"][:2] == [77348, 77458]
    )
    rows = list(zip(pp["taps"], pp["left"], pp["right"], strict=True))
    g, lookup = {}, {}
    for i, (tap, _, _) in enumerate(rows):
        a, b = tap[0], tap[3]
        g.setdefault(a, set()).add(b)
        g.setdefault(b, set()).add(a)
        lookup[a, b] = i, 1
        lookup[b, a] = i, -1
    routes = paths(g, (r.A, r.B))
    result = []
    mean = [Q(0)] * len(rows)
    for f, n in FACE.items():
        j = pp["ids"].index(f)
        nxt = {}
        for tap, lhs, rhs in rows:
            if j in (lhs, rhs):
                a, b = tap[0], tap[3]
                if lhs != j:
                    a, b = b, a
                nxt[a] = b
        assert len(nxt) == 6
        lead, u, v = min(
            ((routes[v, u], u, v) for u, v in nxt.items()),
            key=lambda t: (len(t[0]), t[1]),
        )
        walk = [v]
        while walk[-1] != u:
            walk.append(nxt[walk[-1]])
            assert len(walk) <= 6
        along = list(zip(walk, walk[1:]))
        strokes = lead + [(u, v)] + along + along[-2::-1] + lead[::-1]
        target = [
            3 * (int(lhs == j) - int(rhs == j)) * (1 if n > 0 else -1)
            for _, lhs, rhs in rows
        ]
        if n > 0:
            strokes.reverse()
        for cols in r.MATCHED:
            stock = {
                k: (6 if k == r.A else 0 if k == r.B else 1 if k in cols else 4)
                for k in g
            }
            start = stock.copy()
            pulse = [0] * len(rows)
            for a, b in strokes:
                idx, sign = lookup[a, b]
                swap = r.swap_term(stock[a], stock[b])
                stock[a], stock[b] = swap.left, swap.right
                pulse[idx] += sign * swap.flux
            assert stock == start and pulse == target
        assert sum(t * t for t in target) == 54
        mean = [v + Q(abs(n) * k, 408) for v, k in zip(mean, target, strict=True)]
        result.append(
            dict(face=f, tickets=abs(n), exchanges=[list(z) for z in strokes])
        )
    for value, (tap, _, _) in zip(mean, rows, strict=True):
        a, b = tap[0], tap[3]
        grad = d.get(tuple(sorted((a, b))), 0) * (1 if a < b else -1)
        assert Q(3, 2) * int((a, b) == (r.A, r.B)) - value == Q(3, 2) * grad
    return result


def run(full=False):
    previous = (r.HERE / "readings.json").read_bytes()
    assert json.loads(previous) == r.run(full)
    g, d = gradients()
    norm = certificate(d)
    atoms = {k: v * d[k] / 12 for k, v in g.items() if v}
    assert len(atoms) == 17 and len([1 for x in atoms.values() if x]) == 16
    assert all(x in atoms for x in ((r.A, r.B), r.PAIR))
    total = sum(atoms.values())
    tv = sum(map(abs, atoms.values()))
    g2 = sum(v * v for v in g.values())
    assert g2 == Q(145, 51) and total == Q(25, 1224) and tv == Q(5615, 124848)
    # Worst-case error for arbitrary weights of oscillation one over N waits.
    error2 = 12 * norm * g2 / 144
    assert error2 < Q(101, 1000) ** 2
    # Local seam has transverse squared norm <= 1/3.
    local = atoms[r.PAIR]
    error_local2 = g[r.PAIR] ** 2 * 4 * 12 * norm / (3 * 144)
    assert (5 * local) ** 2 < error_local2 < (6 * local) ** 2
    assert local == Q(145, 249696)
    contrast = 2 * Q(1, 2) * g[r.A, r.B] * Q(1, 12)
    assert contrast == total
    return dict(
        release=r.price.send.m.RELEASE,
        run=r.price.send.m.RUN,
        manifest_sha256=r.price.send.m.PIN,
        matched_sha256=sha256(previous).hexdigest(),
        copy=copy(),
        parked_tours=tours(d),
        stationary_work=str(total),
        absolute_sum=str(tv),
        circulation_norm_squared=str(norm),
        gradient_norm_squared=str(g2),
        squared_weighted_bound=str(error2),
        receiver_squared_bound=str(error_local2),
        receiver_to_total=str(total / local),
        profile=[
            dict(
                contact=list(k),
                voltage_difference=str(g[k]),
                unit_dipole=str(d[k]),
                work=str(x),
            )
            for k, x in atoms.items()
        ],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    opts = parser.parse_args()
    result = run(opts.full)
    if opts.verify:
        assert result == json.loads((HERE / "readings.json").read_text())
        print("Verified the retained order and compact source profile.")
    else:
        print(json.dumps(result, indent=2))
