"""Which local prices are fixed by all sharp transfer and split differences?"""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess

import sympy as sp

from ..escape import measure as archive
from .....coherent_reference import measure as native

OUT = Path(__file__).with_name("readings.json")
PATH = (664, 688, 644)
BRANCH = (691, 689, 666, 667, 665, 998, 999, 996, 1016)
LETTERS = "VULD"
ID = dict(zip(LETTERS, (0, 4, 5, 6), strict=True))


def sites(collider):
    raw = archive.OUT.read_bytes()
    data = json.loads(raw)
    geometry = data["geometry"]
    assert data["manifest_sha256"] == archive.native.MANIFEST
    assert (data["labels"]["664"], data["labels"]["688"]) == (5, 4)
    if collider:
        assert geometry == archive.archive(collider)
        meter = native.HERE / "columns.mjs"
        raw_columns = json.loads(subprocess.check_output(["node", meter, collider]))
        assert sorted(raw_columns) == sorted(native.columns())
    enrolled = {
        archive.edge(a, b)
        for group in geometry["faces"]
        for f in group
        for a, b in archive.sides(f)
    } - set(map(tuple, geometry["missing"]))
    assert len(set(PATH + BRANCH)) == 12
    for route in (PATH, (PATH[1], *BRANCH)):
        assert all(archive.edge(a, b) in enrolled for a, b in zip(route, route[1:]))
    return dict(
        **{k: data[k] for k in ("release", "run", "lead", "manifest_sha256", "base")},
        receipt_sha256=sha256(raw).hexdigest(),
        path=list(PATH),
        branch=list(BRANCH),
    )


def loads(w):
    return sum(a in "UD" for a in w), sum(a in "LD" for a in w)


def charge(a):
    return native.Q[ID[a]]


def outward(word):
    """Two path readings point inward to B. Branch readings point away from B."""
    a, b, c = map(charge, word)
    k = loads(word)[1]
    supplies = [1, 2, 3] * k + [4] * (9 - 3 * k)
    path = [a, c]
    branch = [-sum(native.Q[s] for s in supplies[i:]) for i in range(9)]
    assert branch[0] - sum(path) == b
    assert all(branch[i + 1] - branch[i] == native.Q[supplies[i]] for i in range(8))
    assert -branch[-1] == native.Q[supplies[-1]]
    return path, branch


def words(n):
    return ["".join(w) for w in product(LETTERS, repeat=n)]


def records(n):
    # Directed strict outcomes keep both stock orders. Only the independently
    # corrected difference is common to the two private coin readings.
    ops = {}
    inv = {i: a for a, i in ID.items()}
    for op, a, b, x, y, d, _, _, _ in native.columns():
        if a not in inv or b not in inv:
            continue
        if (a, b) == (x, y) or (op == "exchange" and a > b):
            continue
        for i in range(n - 1):
            for w in words(n):
                if w[i : i + 2] != inv[a] + inv[b]:
                    continue
                new = w[:i] + inv[x] + inv[y] + w[i + 2 :]
                assert loads(w) == loads(new)
                if n == 3:
                    f, g = outward(w)
                    z, h = outward(new)
                    f[i] += d if i == 0 else -d
                    assert (f, g) == (z, h)
                ops[op, w, new] = d
    return ops


def price(w):
    # Redundancy in these columns is harmless. Ranks count distinct functions.
    return sp.Matrix(
        [[int(w[i : i + 2] == pair) for i in range(len(w) - 1) for pair in words(2)]]
    )


def ranks(n):
    space = {w: price(w) for w in words(n)}
    p = len(sp.Matrix.vstack(*space.values()).rref()[1])
    ops = records(n)
    swaps = [space[v] - space[w] for op, w, v in ops if op == "exchange"]
    splits = [space[v] - space[w] for op, w, v in ops if op == "repair"]
    lower, upper = ("VLV", "VUV") if n == 3 else ("VL", "VU")
    gap = space[lower] - space[upper]
    insertion = space["V" * (n - 1) + "U"] - space["V" * n]
    all_gaps = [
        space[w[:i] + "L" + w[i + 1 :]] - space[w]
        for w in space
        for i, a in enumerate(w)
        if a == "U"
    ]
    comparisons = swaps + splits

    def rank(rows):
        return len(sp.Matrix.vstack(*rows).rref()[1])

    out = dict(
        words=len(space),
        local_prices=p,
        swaps=len(swaps),
        split_orders=len(splits),
        swap_rank=rank(swaps),
        work_rank=rank(comparisons),
        with_one_gap=rank([*comparisons, gap]),
        with_all_gaps=rank(comparisons + all_gaps),
        with_one_gap_and_one_insertion=rank([*comparisons, gap, insertion]),
    )
    if n == 3:
        target = space["LUV"] - space["VUV"]
        first = space["LUV"] - space["LVU"]
        second = space["LVV"] - space["VLV"]
        assert target == first + second + gap + insertion
        assert rank([*comparisons, gap, target]) == rank([*comparisons, gap]) + 1
        assert all(
            rank([row, gap, insertion, target]) == rank([row, gap, insertion]) + 1
            for row in comparisons
        )
        # A single corrected split suffices after all exchanges.
        assert all(rank([*swaps, row]) == rank(comparisons) for row in splits)
        out["minimum_additional_work_rows_for_target"] = 2
    return out


def contact(w):
    def value(a, b):
        x, y = ID[a], ID[b]
        return 8 * (native.N[x] - native.N[y]) ** 2 + sp.Rational(int(x != y), 2)

    return value(*w[:2]) + value(*w[1:])


def field(w):
    return sp.Rational(sum(x * x for x in outward(w)[0]), 36)


def read(h):
    def d(x, y):
        return h(x) - h(y)

    upper_move = d("LUV", "LVU")
    lower_move = d("LVV", "VLV")
    gap = d("VLV", "VUV")
    insert = d("VVU", "VVV")
    expected = upper_move + lower_move + gap + insert
    target = d("LUV", "VUV")
    raw = dict(
        upper_move=upper_move,
        lower_move=lower_move,
        gap_at_B=gap,
        upper_at_C=insert,
        prediction=expected,
        direct=target,
        miss=target - expected,
        partner_change=upper_move - d("VUV", "VVU"),
        split=d("LUV", "DVV"),
    )
    return {k: str(x) for k, x in raw.items()}


def run(collider=None):
    source = sites(collider)
    controls = {
        name: read(h)
        for name, h in (
            ("two_path_fields", field),
            ("two_contacts", contact),
            ("contacts_plus_one_per_load", lambda w: contact(w) + sum(loads(w))),
            (
                "contacts_plus_end_to_end",
                lambda w: contact(w) + native.N[ID[w[0]]] * native.N[ID[w[2]]],
            ),
        )
    }
    return dict(
        source=source,
        support=[
            dict(lower_units=k, branch=outward("L" * k + "V" * (3 - k))[1])
            for k in range(4)
        ],
        one_link=ranks(2),
        two_links=ranks(3),
        controls=controls,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("collider", type=Path)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    out = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert OUT.read_text() == out
    else:
        OUT.write_text(out)
