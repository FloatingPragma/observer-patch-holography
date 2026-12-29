"""Construct an order and field predictions from delivered pages. No simulator imports."""

from collections import Counter
from pathlib import Path
from hashlib import sha256
from math import sqrt, comb
import json

HERE = Path(__file__).resolve().parents[1] / "records"
# Native port calibration from the independently checked finite chart.
NEAR = [
    [0, 1, 5, 7, 10, 11],
    [1, 0, 5, 7, 8, 9],
    [2, 3, 4, 6, 10, 11],
    [3, 2, 4, 6, 8, 9],
    [4, 2, 3, 5, 9, 11],
    [5, 0, 1, 4, 9, 11],
    [6, 2, 3, 7, 8, 10],
    [7, 0, 1, 6, 8, 10],
    [8, 1, 3, 6, 7, 9],
    [9, 1, 3, 4, 5, 8],
    [10, 0, 2, 6, 7, 11],
    [11, 0, 2, 4, 5, 10],
]
OPP = [3, 2, 1, 0, 7, 6, 5, 4, 11, 10, 9, 8]


def decode(seals):
    graph = []
    for h, (own, heard) in enumerate(seals):
        assert len(own) == len(heard) == 3
        assert all(x * y == w for x, q, y, w in own)
        row = []
        for k, prefix in enumerate(heard, 1):
            t = len(prefix)
            (j,) = [
                j
                for j, (other, box) in enumerate(seals)
                if h != j and other[:t] == prefix and box[t - 1] == own[:k]
            ]
            row.append(j)
        assert len(set(row)) == 3
        graph.append(row)
    return graph


def distance(graph):
    d = []
    for h in range(len(graph)):
        row = {h: 0}
        todo = [h]
        for i in todo:
            for j in graph[i]:
                assert i in graph[j]
                if j not in row:
                    row[j] = row[i] + 1
                    todo.append(j)
        assert len(row) == len(graph)
        d.append(row)
    return d


def order(g, d, receipts):
    # Past sets via explicit registered dependency edges, excluding self.
    homes = range(len(g))
    radii = [max(row.values()) for row in d]
    past = {}
    arcs = 0

    def write(event, preds):
        nonlocal arcs
        arcs += len(preds)
        past[event] = set(preds)
        for a in preds:
            assert a[1] < event[1]
            past[event].update(past[a])

    for h in homes:
        write((h, 1), [])
        for k in (2, 3):
            write((h, k), [(h, k - 1)])
    for h in homes:
        write((h, 4), [(h, 3)] + [(i, 1 + g[i].index(h)) for i in g[h]])
    common = None
    mismatch = 0
    digest = sha256()
    for r in range(max(radii) + 1):
        for h in homes:
            if r > radii[h]:
                continue
            now = h, 4 + r
            if r:
                write(now, [(j, r + 3) for j in [h, *g[h]]])
            # Independent derivation via the actual seals and the distance law.
            held = {i for batch in receipts[h][: r + 1] for i in batch}
            assert held == {i for i in homes if d[h][i] <= r}
            expected = {(i, k) for i in held for k in (1, 2, 3)}
            for i in held:
                expected.update(
                    (j, k) for j in g[i] for k in range(1, 2 + g[j].index(i))
                )
            expected.update((i, 4 + a) for i in held for a in range(1 + r - d[h][i]))
            expected.remove(now)
            assert past[now] == expected
            if r == radii[h]:
                common = past[now].copy() if common is None else common & past[now]
    for event, deps in sorted(past.items()):
        h, k = event
        digest.update(repr((event, sorted(deps))).encode())
        mismatch += sum(
            1
            for i in homes
            for t in range(1, 4)
            if (i, t) != event and ((i, t) in deps) != (t + d[h][i] <= k)
        )
    assert (0, 1) not in past[1, 2] and mismatch > 0
    assert common == {(i, k) for i in homes for k in range(1, 5)}
    n = len(past)
    strict = sum(map(len, past.values()))
    return dict(
        events=n,
        arcs=arcs,
        strict=strict,
        incomparable=n * (n - 1) // 2 - strict,
        common_past=len(common),
        order_digest=digest.hexdigest(),
        postseal_strict=sum(a[1] >= 4 for deps in past.values() for a in deps),
        reply_distance_discrepancies=mismatch,
    )


def predict(start, settings):
    sign = start
    count = 0
    for p, q in zip(settings, settings[1:]):
        sign *= 1 if q in NEAR[p] else -1
        count += int(p != q and p != OPP[q])
    return sign, count


def third_sign(seals, k):
    tally = Counter()
    clues = []
    for h, (own, _) in enumerate(seals):
        forecast, n = predict(own[k][3], [z[1] for z in own[k:]])
        target = own[-1][3]
        tally[n, target == forecast] += 1
        clues.append([h, forecast, n, target])
    assert not tally[0, False]
    rows = {}
    for n in range(3 - k):
        total = tally[n, True] + tally[n, False]
        if not total:
            continue
        p = (1 + 5 ** (-n / 2)) / 2
        hits = tally[n, True]
        rows[n] = dict(
            correct=hits,
            total=total,
            probability=p,
            expected=total * p,
            sd=sqrt(total * p * (1 - p)),
            fair_upper_tail=sum(comb(total, i) for i in range(hits, total + 1))
            / 2**total,
        )
    return dict(readings=rows, forecast_oblique_count_observed=clues)


def shells(books):
    s = [sum(w for x, q, y, w in own) for own, incoming in books["seals"]]
    return [[sum(s[i] for i in batch) for batch in log] for log in books["arrivals"]]


def field(case, g, d):
    vals = shells(case)
    good = bad = weighted = 0
    records = []
    # S_{r+1} = (sum across neighbours - B*S_{r-1} - A*S_r)/C
    # Derive multiplicities only from independent contact geometry.
    for i, row in enumerate(g):
        for r in range(len(vals[i]) - 1):
            layers = {r - 1: set(), r: set(), r + 1: set()}
            score = 0
            for t in row:
                for v in case["arrivals"][t][r]:
                    if d[i][v] == r + 1:
                        mult = sum(d[z][v] == r for z in row)
                        score += sum(a[-1] for a in case["seals"][v][0]) * (6 // mult)
            for v, radius in d[i].items():
                if radius in layers:
                    layers[radius].add(sum(d[j][v] == r for j in row))
            actual = vals[i][r + 1]
            assert score == 6 * actual
            weighted += 1
            if r == 0:
                layers[-1] = {0}
            if any(len(s) != 1 for s in layers.values()):
                continue
            b, a, c = [next(iter(s)) for s in layers.values()]
            total = sum(vals[t][r] for t in row)
            numerator = total - b * (vals[i][r - 1] if r else 0) - a * vals[i][r]
            good += int(numerator == actual * c)
            bad += int(numerator + 1 != actual * c)
            assert c > 0 and numerator == actual * c
            if i == 0:
                records.append(
                    dict(tick=4 + r, neighbour_total=total, b=b, a=a, c=c, next=actual)
                )
    return dict(
        shells=vals,
        scalar_predictions=good,
        unit_errors_detected=bad,
        weighted_predictions=weighted,
        observer_0=records,
    )


def read(case):
    g = decode(case["seals"])
    d = distance(g)
    out = order(g, d, case["arrivals"])
    assert g == case["addresses"]
    assert [len(x) + 3 for x in case["arrivals"]] == [max(a.values()) + 4 for a in d]
    f = field(case, g, d)
    print(
        case["n"],
        case["seed"],
        out["events"],
        out["strict"],
        out["common_past"],
        f["scalar_predictions"],
        f["weighted_predictions"],
    )
    return dict(
        n=case["n"],
        seed=case["seed"],
        order=out,
        field=f,
        one=third_sign(case["seals"], 1),
        two=third_sign(case["seals"], 0),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    cases = json.loads((HERE / "books.json").read_text())["runs"]
    out = [read(c) for c in cases]
    for i in (0, 1):
        assert [s[0] for s in cases[i]["seals"]] == [
            s[0] for s in cases[i + 2]["seals"][:20]
        ]
    for n in (20, 80):
        assert len({a["order"]["order_digest"] for a in out if a["n"] == n}) == 1
    print(out[0]["order"], out[-1]["order"])
    print(out[-1]["one"]["readings"], out[-1]["two"]["readings"])
    print(out[0]["field"]["observer_0"], out[0]["field"]["shells"][0])
    (HERE / "readings.json").write_text(json.dumps(out, indent=2) + "\n")
