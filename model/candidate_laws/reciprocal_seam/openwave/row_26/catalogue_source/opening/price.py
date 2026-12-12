"""A native strict opening with radiation paid for by the stationary gradient."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from struct import Struct

from sympy import Matrix, zeros
from .....electric import repair_terms
from ..broadcast import stock, read as send

HERE = Path(__file__).resolve().parent
DEPTH = [3, 5]
COLOURS = [
    [(1360104230, 1360104236, 1360103515), (1360103506, 1360103519, 1360103516)],
    [
        (1360241573, 1360241574, 1360241580),
        (1360241573, 1360241241, 1360241234),
        (1360241573, 1360241241, 1360241240),
    ],
]
FILES = ("keys.u64", "neighbors.u32", "reverse.u8", "rows.u8")
PIN = "0b4404f8cb4c5998112785db8db16a9e198c0992a6199d51fb8fdad37d580dbe"


def sample():
    stock.verify(True)
    out = []
    base = send.m.ARCHIVE / send.m.RUN / "material"
    for depth, (a, b, _) in zip(DEPTH, stock.ORDINALS.values(), strict=True):
        seen = {}
        todo = {a, b}
        for _ in range(depth + 1):
            add = set()
            for i in sorted(todo):
                values = []
                for name in FILES:
                    fmt = Struct(stock.FORMATS[name])
                    with (base / name).open("rb") as f:
                        f.seek(fmt.size * i)
                        values.append(fmt.unpack(f.read(fmt.size)))
                key, peers, rev, record = values
                assert record[47] == 1 and all(
                    (x >> 4) in (0, 1, 3) for x in record[4:7]
                )
                mask = [x >> 4 for x in record[4:7]]
                seen[i] = [i, key[0], list(peers), list(rev), mask, record[7]]
                add.update(j for j, s in zip(peers, mask, strict=True) if s != 3)
            todo = add - set(seen)
        out.append(list(seen.values()))
    return out


def chart(rows, depth):
    lookup = {r[0]: r for r in rows}
    assert len(lookup) == len(rows)
    a, b = rows[:2]
    todo = {a[0], b[0]}
    seen = set()
    edges = set()
    for _ in range(depth):
        add = set()
        for i in todo:
            _, _, peer, back, state, mask = lookup[i]
            assert len(set(peer)) == 3
            for k, (j, r, t) in enumerate(zip(peer, back, state, strict=True)):
                if t == 3:
                    continue
                _, _, other, rev, s, flags = lookup[j]
                assert mask >> k & 1 and flags >> r & 1
                assert (other[r], rev[r], s[r]) == (i, k, t)
                edges.add(tuple(sorted((i, j))))
                add.add(j)
        seen.update(todo)
        todo = add - seen
    assert todo and seen | todo == set(lookup)
    assert tuple(sorted((a[0], b[0]))) in edges
    order = sorted(seen) + sorted(todo)
    ids = [lookup[i][1] for i in order]
    assert len(set(ids)) == len(ids)
    lap = zeros(len(ids))
    for i, j in edges:
        x, y = order.index(i), order.index(j)
        lap[x, x] += 1
        lap[y, y] += 1
        lap[x, y] = lap[y, x] = -1
    m = len(seen)
    # Unused exterior contacts are either deleted or shorted together.
    lo = lap[:m, :m].inv()
    hi = lap[:-1, :-1].inv()[:m, :m]
    return ids[:m], lo, hi, lap


def pair(bounds):
    return [str(Q(x)) for x in bounds]


def bracket(ids, lo, hi, lap, case):
    a, b = case["formed"]
    d = Matrix([int(i == a) - int(i == b) for i in ids])

    def interval(x):
        vals = [Q(x.dot(g * x)) for g in (lo, hi)]
        assert vals[0] <= vals[1]
        return vals

    R = interval(d)

    radiation = [(1 - x) / 4 for x in R[::-1]]
    assert radiation[0] > Q(case["energy"])
    trials = []
    for colours in COLOURS[int(a == 1360241572)]:
        assert len(set(colours) | {a, b}) == 5
        q = Matrix([int(i in colours) - 3 * int(i == a) for i in ids])
        assert sum(q) == 0
        before = interval(q)
        after = interval(q + 3 * d)
        opposite = interval(q - 3 * d)
        voltage = [(after[i] - opposite[1 - i]) / 12 for i in (0, 1)]
        gain = [(6 * x + 9) / 36 for x in voltage]
        if lo * d == hi * d:
            assert before[0] == before[1] and after[0] == after[1]
            assert gain[0] == gain[1] == (after[0] - before[0]) / 36 + radiation[0]
        trials.append(
            dict(
                colours=colours,
                stationary_before=pair(x / 36 for x in before),
                stationary_moved=pair(x / 36 for x in after),
                seam=pair(voltage),
                field_change_if_moved=pair(gain),
                mean_change=pair(x / 2 for x in gain),
            )
        )
    assert Q(trials[0]["mean_change"][1]) < 0 < Q(trials[-1]["mean_change"][0])
    answer = dict(
        faces=case["face"],
        partners=[a, b],
        resistance=pair(R),
        transverse_on_move=pair(radiation),
        odd_on_move=case["energy"],
        receiver=case["receiver"],
        trials=trials,
    )
    if lo * d == hi * d:
        line = lo * d
        # A potential identically zero beyond the named interior solves
        # the full dipole equation at every boundary vertex as well.
        outside = zeros(lap.rows - len(ids), 1)
        assert lap * line.col_join(outside) == d.col_join(outside)
        default = Q(-line[ids.index(a)])
        cost = {i: Q(x - line[ids.index(a)]) for i, x in zip(ids, line, strict=True)}
        assert default == -Q(29, 204)
        assert len([i for i in ids if cost[i] == default]) >= 3
        choices = list(combinations(sorted(set(ids) - {a, b}), 3))
        vals = {t: sum(cost[i] for i in t) for t in choices}
        balance = [t for t, v in vals.items() if v == -Q(3, 2)]
        assert balance == [tuple(sorted(trials[1]["colours"]))]
        answer["census"] = dict(
            inside=len(ids),
            outside_level=str(default),
            levels={str(i): str(cost[i]) for i in sorted(ids)},
            choices=len(choices),
            balanced=balance,
            decreasing=sum(v < -Q(3, 2) for v in vals.values()),
        )
    return answer


def run(full=False):
    pinned = (HERE / "sample.json").read_bytes()
    assert sha256(pinned).hexdigest() == PIN
    rows = json.loads(pinned)
    if full:
        assert sample() == rows
    raw = (send.HERE / "readings.json").read_bytes()
    data = json.loads(raw)
    assert data["manifest_sha256"] == send.m.PIN
    terms = repair_terms(6, 0)
    assert len(terms) == 4
    assert sum(x.amplitude**2 for x in terms if x.flux == 3) == Q(1, 2)
    assert sum(x.amplitude**2 for x in terms if x.flux == 0) == Q(1, 2)
    pairs, patches, _ = send.m.source_data()
    results = []
    for depth, db, row in zip(DEPTH, rows, data["cases"], strict=True):
        assert set(row["formed"]) == {r[1] for r in db[:2]}
        rec = bracket(*chart(db, depth), row)
        (patch,) = [
            p for pair, p in zip(pairs, patches, strict=True) if pair[:2] == row["face"]
        ]
        (j,) = [j for j, t in enumerate(patch["taps"]) if t[:6] == row["receiver"]]
        (e,) = [i for i, t in enumerate(patch["taps"]) if [t[0], t[3]] == row["formed"]]
        assert patch["e"][e] == 3 and not set(row["formed"]) & {
            row["receiver"][0],
            row["receiver"][3],
        }
        pulse = [3 * int(i == e) for i in range(len(patch["taps"]))]
        effect = send.step(patch, pulse)[j]
        assert effect
        results.append(
            dict(**rec, electric_step=str(effect), mean_electric=str(effect / 2))
        )
    return dict(
        release=send.m.RELEASE,
        run=send.m.RUN,
        manifest_sha256=send.m.PIN,
        sample_sha256=PIN,
        source_sha256=sha256(raw).hexdigest(),
        cases=results,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", action="store_true")
    cli.add_argument("--verify", action="store_true")

    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Keep the exact checks enabled")
    result = run(args.archive)
    if args.verify:
        assert send.m.matches(HERE / "readings.json", result)
        print("Verified both native openings and the balanced colour census.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
