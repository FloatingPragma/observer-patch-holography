"""Full Janus settlements. Count tapes and exact masses separately."""

import json
import sys
from collections import Counter, defaultdict
from itertools import product

from .. import law, network

HERE = law.RECORDS / "hierarchy"
DEN = 40**3


def weight(offers):
    a, b = 1, 0
    for q, u in offers:
        c, d = law.weight(q, u)
        a, b = a * c + 5 * b * d, a * d + b * c
    return a, b


def experiment(arm):
    q = {"oblique": (1, 0, 1), "aligned": (0, 0, 0)}[arm]
    others = law.opening(20, 321)[1:]
    table, counts, joint, totals = {}, Counter(), defaultdict(Counter), Counter()
    moments = [[0, 0] for _ in range(8)]
    for poles in product(range(12), repeat=3):
        offers = tuple(zip(q, poles, strict=True))
        opening = ((0, offers),) + others
        pages, books, _, versions = law.run(0, opening, order=2)
        assert versions[19][-1] == 9 and len(books[19][-1]) == 20
        seal = books[19][-1][0]
        assert all(log[-1][0] == seal for log in books)
        own = seal[0]
        assert tuple(r.q for r in own) == q and all(r.x * r.y == r.w for r in own)
        types = tuple(2 * int(r.x < 0) + (r.y < 0) for r in own)
        net = types[0] ^ types[1] ^ types[2]
        distinct = int(len(set(types)) == 3)
        w = "".join("+" if row.w > 0 else "-" for row in own)
        value = h = 0
        for t in types:
            value ^= sum(1 << (s - 1) for s in range(1, 4) if t and t & s == t)
            if t:
                h ^= 1 << (t - 1)
        a, b = weight(offers)
        for mask, coeffs in enumerate(moments):
            sign = 1 - 2 * ((mask & h).bit_count() % 2)
            coeffs[0] += sign * a
            coeffs[1] += sign * b
        key = f"{w}/{net}"
        counts[distinct] += 1
        for c, v in zip("ab", (a, b)):
            joint[key][c + str(distinct)] += v
            totals[c + str(distinct)] += v
        table[poles] = (types, w, net, distinct, value, a, b)
    paired = 0
    example = None
    for poles, (types, w, z, d, value, a, b) in table.items():
        if len(set(w)) == 1:
            assert not d
            continue
        majority = "+" if w.count("+") == 2 else "-"
        pair = [w.index(majority), w.index("+" if majority == "-" else "-")]
        other = tuple(network.opp[u] if i in pair else u for i, u in enumerate(poles))
        t2, w2, z2, d2, v2, a2, b2 = table[other]
        assert (w2, z2, d2, a2, b2) == (w, z, 1 - d, a, b)
        assert v2 ^ value == 7
        assert all(t2[i] == (t ^ (3 if i in pair else 0)) for i, t in enumerate(types))
        paired += 1
        if example is None and not d:
            example = dict(
                poles=[poles, other],
                types=[types, t2],
                verdicts=w,
                net=z,
                summary=[value, v2],
                exact_mass_each=[a, b, DEN],
            )
    assert totals["a0"] + totals["a1"] == DEN and totals["b0"] + totals["b1"] == 0
    assert (totals["a1"], totals["b1"]) == (
        (22400, -3200) if arm == "oblique" else (0, 0)
    )
    for key, c in joint.items():
        if len(set(key[:3])) > 1:
            assert (c["a1"], c["b1"]) == (c["a0"], c["b0"])
    relation = {(r[2], r[3], r[4]) for r in table.values()}
    assert (
        len(relation) == len({r[2] for r in relation}) == len({r[:2] for r in relation})
    )
    return dict(
        seed=321,
        screen=20,
        author=0,
        receiver=19,
        version=9,
        opening=0,
        requests=q,
        runs=len(table),
        tapes_by_distinct=dict(counts),
        paired_tapes=paired,
        different_journals=len({r[0] for r in table.values()}),
        net_distinct_summary=sorted(relation),
        example=example,
        histogram_moments=moments,
        mass_format="(a + b sqrt(5))/64000, suffix 1 means three distinct",
        total=dict(totals),
        by_verdict_and_net={k: dict(v) for k, v in joint.items()},
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    arm = sys.argv[1]
    data = experiment(arm)
    (HERE / (arm + ".json")).write_text(
        json.dumps(data, sort_keys=True, indent=2) + "\n"
    )
    print(data["total"], data["example"])
