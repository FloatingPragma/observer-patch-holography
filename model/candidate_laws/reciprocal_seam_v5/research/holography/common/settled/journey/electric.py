"""Keep the archived charges and electric fields of the central eight sites."""

import json
from functools import cache
from itertools import combinations, pairwise
from math import log

import numpy as np
from flint import arb, ctx
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import spsolve

from ..returns import survey as s
from . import clock as c

DEN = 10**14
VDEN = 10**13
CONTACTS = (3, 4, 9, 8, 2, 10, 6, 7, 5)
ALL = tuple(range(3, 11))
PLUS = (3, 4, 9, 10)
STATES = [(i, q) for q in combinations(ALL, 4) for i in ALL if i not in q]
INDEX = {state: n for n, state in enumerate(STATES)}
WIDTH = len(STATES)
N = WIDTH * len(CONTACTS)


def archive():
    raw = c.history()
    assert tuple(sorted(range(2, 11), key=lambda j: raw["visits"][j])) == CONTACTS
    r = json.loads((s.HERE / "sites.json").read_text())
    rows = {j[0] + r["base"]: j for j in r["rows"]}
    sites = raw["line"]
    status = []
    for i in ALL:
        row = rows[sites[i]]
        initial = s.dynamics.Q[row[4]]
        final = initial + sum(v for v in row[5] if v != -128)
        load = bytes.fromhex(row[3])[1]
        status.append((load, final))
        for j, rank in s.lens.links(row).items():
            if rank:
                peer = rows[j + r["base"]]
                slot = row[2].index(j)
                other = peer[2].index(row[0])
                assert s.lens.links(peer)[row[0]] == rank
                assert row[5][slot] + peer[5][other] == 0
    assert tuple(i for i, (l, q) in zip(ALL, status, strict=True) if q == 1) == PLUS
    assert all(
        q == int(i in PLUS) and l == int(i in (*PLUS, 8))
        for i, (l, q) in zip(ALL, status, strict=True)
    )
    fields = {}
    for i, j in pairwise(ALL):
        row = rows[sites[i]]
        fields[i] = row[5][row[2].index(sites[j] - r["base"])]
    assert fields == {j: 4 * int(j == 9) for j in ALL[:-1]}
    return {
        "manifest": raw["manifest"],
        "homes": sites[3:11],
        "load_charge": status,
        "fields_right": fields,
        "ranks": [raw["visits"][j] for j in CONTACTS],
    }


@cache
def rate(jump):
    # hopping probability and the maximum local entropy deficit in nats.
    with ctx.workprec(200):
        if not jump:
            return (DEN // 2, 0)
        g = arb.pi() / 4
        d = arb(jump) / 216
        y = (g * g + d * d).sqrt()
        p = (g * y.sin() / y) ** 2
        z = int(float(p) * DEN + 0.5)
        assert abs(p * DEN - z) < 1
        e = arb(2).log() + p * p.log() + (1 - p) * (1 - p).log()
        assert e >= 0
        cost = int(float(e) * DEN) + 1
        assert cost - 1 < e * DEN < cost
        return z, cost


def process(fields):
    # Disjoint gates commute. Stop before the designated boundary observation.
    stay, swap, hops, active, levels, loss = ([] for _ in range(6))
    for phase, j in enumerate(CONTACTS):
        for i, q in STATES:
            h = i in (j, j + 1)
            active.append(h)
            levels.append(j)
            nxt = ((phase + 1) % len(CONTACTS)) * WIDTH
            stay.append(nxt + INDEX[i, q])
            if j in (2, 10):
                swap.append(stay[-1])
                hops.append(0)
                loss.append(0)
                continue

            def other(k, j=j):
                return 2 * j + 1 - k if k in (j, j + 1) else k

            q2 = tuple(sorted(map(other, q)))
            swap.append(nxt + INDEX[other(i), q2])
            E = fields[j] + sum(y <= j for y in q) - sum(y <= j for y in PLUS)
            dE = int(j in q2) - int(j in q)
            jump = abs(dE * (2 * E + dE))
            rate_num, cost = rate(jump)
            hops.append(rate_num)
            loss.append(cost if h else 0)
    return [np.asarray(x) for x in (stay, swap, hops, active, levels, loss)]


def solve(markov, a, b):
    stay, swap, hops, active, levels, _loss = markov
    dead = active & ((levels == a) | (levels == b))
    src = np.flatnonzero(~dead)
    probs = hops[src] / DEN
    kernel = coo_matrix(
        (np.r_[1 - probs, probs], (np.tile(src, 2), np.r_[stay[src], swap[src]])),
        shape=(N, N),
    ).tocsr()
    reward = np.column_stack(
        (~dead, active & ~dead, *[active & ~dead & (levels == k) for k in c.BIRTH])
    )
    x = spsolve(eye(N, format="csr") - kernel, reward.astype(float))
    # Integer Bellman residuals incl. error in every transfer probability.
    I = np.rint(x * VDEN).astype(np.int64)
    assert I.min() >= 0 and I.max() < 10**17
    diff = (I[swap] - I[stay]).astype(object)
    err = (I - reward.astype(np.int64) * VDEN - I[stay]).astype(object) * DEN - hops[
        :, None
    ] * diff
    err = abs(err) + abs(diff)
    err[dead] = abs(I[dead].astype(object)) * DEN
    assert int(err.max()) * 10**11 < DEN * VDEN
    # z=(I-K)^{-1} 1 is bounded by this positive supersolution.
    assert int(I[:, 0].max()) < 399 * VDEN, (a, b, x.max())
    assert int(err.max()) * 400 * 10**9 < DEN * VDEN
    output = {}
    for k, col in ((5, 2), (7, 3)):
        if not a < k < b:
            output[k] = {"birth": 0.0, "active": 0.0}
            continue
        ids = [INDEX[v, PLUS] for v in (k, k + 1)]
        output[k] = {
            "birth": round(float(1 + x[ids, col].mean()), 12),
            "active": round(float(1 + x[ids, 1].mean()), 12),
        }
    return output


def table():
    raw = archive()
    chain = process(raw["fields_right"])
    rows = {}
    for a, b in combinations(range(2, 11), 2):
        if not (a < 5 < b or a < 7 < b):
            continue
        z = solve(chain, a, b)
        goal = float(c.unit(7, a, b)["birth"] - c.unit(5, a, b)["birth"])
        shift = z[7]["birth"] - z[5]["birth"]
        rows[f"{a}-{b}"] = {
            "arms": z,
            "blank": goal,
            "deviation": shift - goal,
            "nats": shift * log(2),
        }
    return {
        "input": raw,
        "birth_error_upper": 2e-9,
        "worst_bias_nats": int(chain[-1].max()) / DEN,
        "cuts": rows,
    }


if __name__ == "__main__":
    print(json.dumps(table(), indent=2))
