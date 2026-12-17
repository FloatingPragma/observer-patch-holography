"""Recover signed link fluxes from cuts and one fixed-site probability."""

import json
from itertools import combinations, pairwise, permutations, product
from pathlib import Path

import numpy as np

from ...cycle import panel
from ...receivers import stream
from ..consensus import response as r
from ..join import placement as z
from .geometry import check

HERE = Path(__file__).resolve().parent
BASE = panel.BASE
COLOURS = (8, 11, 5, 11, 15, 3, 12, 2, 0, 9, 10, 3, 5, 14, 1)
CLIQUE = (790, 796, 1104, 1106, 1107, 1113, 1118)
PIN = {
    "consensus/certificate": "71c7ee6ee7ec9228ee612bece88a5d5b0db3b0d215cdda3c59c81ac336cd46a0",
    "consensus/counts": "a43a131a5060d47b948e626a4ae6365ae4b71c12dfc6c4a7d664aba67a7e264f",
    "boundary/result": "1b8248d6429ea7cab9b6196f6e73fabf7486192c95c69410bb0ba3ee4aba1361",
    "boundary/forecast": "182ce36dea92979d44c987e1aac1b020b1a5c12470b0b32f81e8addafa57bfba",
    "join/proof": "aab521670b633c0851993095345e3dff55095e0c43461ceff577d13b4730a5be",
    "stationarity/ceiling": "2c914ce682555d5fd262c7905fa2f00ccb1dfa4e38ac53160df5ad273b844fd0",
}


def read(name):
    return panel.read(HERE.parent / (name + ".json"), PIN[name])


def data():
    reg, f, match = r.load()
    sites = reg["sites"]
    assert (
        len(set(f)) == 432
        and reg["sha256"] == stream.PIN == read("stationarity/ceiling")["manifest"]
    )
    edges = [(a, b) for _, a, b in reg["order"]]
    D = np.array(
        [[int(a == k) - int(b == k) for k in sites] for a, b in edges], dtype=int
    )
    cycles = []
    for loop, value in read("boundary/result")["archive"]["oriented_cycle_sums"]:
        pairs = set(pairwise(loop))
        c = np.array([int((a, b) in pairs) - int((b, a) in pairs) for a, b in edges])
        assert not np.any(c @ D) and c @ f[match] == value
        cycles.append(c)
    Z = np.array(cycles)
    assert Z[:, [6, 0]].tolist() == [[1, 0], [0, 1]]
    assert all(v[0] == v[6] == 0 for v in f)
    return reg, np.array(f), match, D, Z


def extended(reg, F, match, D, Z):
    plan = r.topology(r.tree(reg), 1104)
    n = 0
    rates = []
    smallest = (10**16, 0)
    base = (10**16, 0)
    trial = read("consensus/counts")
    hits = trial["senders"]["1104"]["counts"]

    alias = 0
    with r.ctx.workprec(r.PREC):
        shifts = np.array(list(product(range(-4, 5), repeat=2))) @ Z
        for i, f in enumerate(F):
            fam = [tuple(map(int, v)) for v in f + shifts if np.max(abs(v)) <= 4]
            assert np.all(np.asarray(fam) @ D == f @ D)
            p = [r.one(plan, x, 13)[-1] for x in fam]
            grid = [round(float(t) * 10**15) for t in p]
            assert all(abs(t * 10**15 - v) < 1 for t, v in zip(p, grid, strict=True))
            rates.extend((v, i) for v in grid)
            assert abs(
                hits[i] * 10**15 - grid[fam.index(tuple(f))] * trial["n"]
            ) < trial["n"] * (R - 2)
            n += len(p)
            gap = r.gaps(p)["lower_e15"]
            a = fam.index(tuple(f))
            near = min(abs(w - p[a]) for j, w in enumerate(p) if j != a)
            near15 = int(float(near) * 1e15) - 1
            assert near * 10**15 > near15
            if gap <= 2 * R:
                alias += 1
            if i == match:
                obs = {
                    "compatible": len(fam),
                    "minimum_e15": gap,
                    "nearest_e15": near15,
                }
            smallest = min(smallest, (gap, i))
            base = min(base, (near15, i))
    support = np.array([r[0] for r in rates])
    two = (F @ D) @ ((np.array(COLOURS)[:, None] >> np.array([0, 2])) & 1)
    sizes = []
    for k, hit in enumerate(hits):
        loc = np.flatnonzero(abs(support - hit * 10**15 / trial["n"]) < R + 2)
        sizes.append(len(loc))
        assert [
            rates[u][1] for u in loc if np.array_equal(two[rates[u][1]], two[k])
        ] == [k]
    assert alias == 0
    return {
        "max_candidates_before_cuts": max(sizes),
        "ambiguous_trials_before_cuts": sum(n > 1 for n in sizes),
        "matched_before_cuts": sizes[match],
        "decoded_trials_after_cuts": len(hits),
        "joint": joint(rates, F @ D),
        "complete_fields": n,
        "minimum_e15": smallest,
        "nearest_opening_e15": base,
        "caution": alias,
        "archive": obs,
    }


R = 107_463_802


def joint(rates, balances):
    # Two ideal probabilities can occupy a common observed window if a common shot count fits.
    pairs = set()
    rates = sorted(rates)
    for k, (value, i) in enumerate(rates):
        for l in range(k + 1, len(rates)):
            v, j = rates[l]
            delta = v - value
            if delta > 2 * R + 2:
                break
            assert delta < 2 * R - 6 and i != j
            pairs.add(tuple(sorted([i, j])))
    arms = sorted(pairs)
    difference = np.array([balances[i] - balances[j] for i, j in arms])
    masks = (np.arange(1, 1 << 14)[:, None] >> np.arange(15)) & 1
    good = masks @ difference.T != 0
    n = good.sum(axis=1)
    best = n.argmax()
    cols = [0, 2]
    m = (np.array(COLOURS)[:, None] >> np.array(cols)) & 1
    assert n[best] < len(arms) and np.all(np.any(difference @ m != 0, axis=1))
    bins = {}
    values = balances @ m
    triple_masks = []
    assert ((R - 1 - 10_000) ** 2) * 2**50 < 13 * 10**30 < ((R - 10_000) ** 2) * 2**50
    for k, (v, u) in enumerate(rates):
        bins.setdefault(tuple(values[u]), []).append(v)
        if k + 3 < len(rates):
            assert rates[k + 3][0] - v > 2 * R + 2
        if k + 2 < len(rates) and rates[k + 2][0] - v <= 2 * R + 2:
            # Record one adaptive cut for each possible triple.
            keys = [a for _, a in rates[k : k + 3]]
            seq = masks @ balances[keys].T
            keep = np.flatnonzero(
                (seq[:, 0] != seq[:, 1])
                & (seq[:, 0] != seq[:, 2])
                & (seq[:, 1] != seq[:, 2])
            )
            assert len(keep)
            triple_masks.append([keys, int(keep[0] + 1)])
    gap = min(b - a - 2 for row in bins.values() for a, b in pairwise(row))
    assert gap > 2 * R
    return {
        "two_cut_minimum_e15": gap,
        "adaptive_triples": triple_masks,
        "confusable_balance_pairs": len(arms),
        "best_single_cut_distinguished": int(n[best]),
        "examined": len(masks),
        "two_cut_columns_zero_based": cols,
    }


def cut_codes(sites, Q, match):
    # Every home subset has a complement of opposite flux.
    mask = (np.array(COLOURS)[:, None] >> np.arange(4)) & 1
    cuts = Q @ mask
    assert len(set(map(tuple, cuts))) == len(Q) == 432 and np.all(Q.sum(axis=1) == 0)
    C = [sites.index(k) for k in CLIQUE]
    i, j = np.triu_indices(len(Q), 1)
    diff = Q[i] - Q[j]
    outside = [k for k in range(15) if k not in C]
    small = np.unique(diff[np.all(diff[:, outside] == 0, axis=1)][:, C], axis=0)
    assert all(
        any(set(np.flatnonzero(row)) == set(pair) for row in small)
        for pair in combinations(range(7), 2)
    )
    # Complement cuts so the first home is 000. The other six must be distinct.
    colours = np.array([(0, *p) for p in permutations(range(1, 8), 6)])
    same = np.ones((len(small), len(colours)), dtype=bool)
    for bit in range(3):
        same &= (small @ ((colours.T >> bit) & 1)) == 0
    assert same.any(axis=0).all()
    return {
        "members": [
            [s for s, v in zip(sites, col, strict=True) if v] for col in mask.T
        ],
        "archived": cuts[match].tolist(),
        "clique": list(CLIQUE),
        "differences": len(small),
        "failed_triples": len(colours),
        "distinct": len(cuts),
    }


def all_senders(reg, fields, match):
    cert = read("consensus/certificate")
    trials = read("consensus/counts")
    path = HERE.parent / "consensus/rates.json"
    rates = panel.read(path, trials["rates_sha256"])
    n = trials["n"]
    assert n == 2**50 and R >= trials["radius"] * 10**15
    answers = {}
    for site in map(str, reg["sites"]):
        values = rates[site]
        assert len(fields) == len(values)
        assert cert["senders"][site]["thirteen"]["lower_e15"] > 2 * R
        counts = trials["senders"][site]["counts"]
        for k, hit in enumerate(counts):
            assert abs(hit * 10**15 - values[k] * n) < n * (R - 2)
        assert len(counts) == len(fields)
        answers[site] = counts[match]
    return {
        "recovered": len(answers) * len(fields),
        "trials": n,
        "radius_e15": R,
        "matched_counts": answers,
    }


def archive(reg, fields, k, D):
    rows = stream.read_verified("catalogue/central.json", reg["records"], stream.ROOT)
    observed = {tuple(v - BASE for v in r["owners"]): r for r in rows}
    q = dict.fromkeys(reg["sites"], 0)
    for (_, a, b), f in zip(reg["order"], fields[k].tolist(), strict=True):
        row = observed[a, b]
        delta = [
            w - v for v, w in zip(row["charges_in"], row["charges_out"], strict=True)
        ]
        assert delta == [f, -f]
        q[a] += delta[0]
        q[b] += delta[1]
    assert list(q.values()) == (fields[k] @ D).tolist()
    forecast = read("boundary/forecast")
    assert len(forecast) == 19 and forecast["matched"]["fields"] == [fields[k].tolist()]
    checks = read("boundary/result")
    assert checks["archive"]["sum_per_home_on_enrolled_links"] == {
        str(k): v for k, v in q.items()
    }
    return {
        "home_charge_changes": q,
        "endpoint_checks": len(reg["order"]) * 2,
        "oriented_cycle_sums": checks["archive"]["oriented_cycle_sums"],
    }


def compare():
    reg, fields, k, D, Z = data()
    sites = reg["sites"]
    proof = read("join/proof")
    assert (
        proof["order"]["coordinates"] == [list(t) for t in z.ROWS]
        and sites == proof["sites"]
    )
    return {
        "manifest": reg["sha256"],
        "sources": PIN,
        "edges": reg["order"],
        "sites": sites,
        "geometry": check(sites, [tuple(row[1:]) for row in reg["order"]], BASE),
        "cuts": cut_codes(sites, fields @ D, k),
        "matched": k,
        "archive": archive(reg, fields, k, D),
        "native_trials": all_senders(reg, fields, k),
        "extended": extended(reg, fields, k, D, Z),
    }


if __name__ == "__main__":
    answer = compare()
    (HERE / "proof.json").write_text(json.dumps(answer, indent=2) + "\n")
    print(answer["extended"])
