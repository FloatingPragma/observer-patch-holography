"""Check two sharp delay tolerances by signed payment identities and strict dates."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
BOOK = run_path(str(HERE.parent / "early.py"))
CHECKS = {
    "12-50": (24, 28, 4, 3, F(19003, 259), F(8288, 1202501), F(2999407, 4810004)),
    "14-50": (24, 28, 4, 2, F(2295, 32), F(8288, 1202501), F(2999407, 4810004)),
    "12-31": (54, 56, 1, 3, F(25), F(7, 270), F(127, 54)),
    "0-31": (54, 56, 1, 2, F(95, 7), F(7, 270), F(127, 54)),
}
DIGEST = "b7f7e13431d96ebd9b7d5a6868aa4ae3f1e7169818072da20ef98dc68bad3a01"


def extend(pred, dates):
    """Give every signed entry a date, respecting all fixed dates and strict arrows."""
    tick = len(pred) + 1
    succ = defaultdict(list)
    left = {}
    for y, old in pred.items():
        left[y] = len(old)
        for x in old:
            succ[x].append(y)
    ready = deque(v for v in pred if not left[v])
    actual = {}
    while ready:
        y = ready.popleft()
        earliest = max((actual[x] for x in pred[y]), default=-tick) + 1
        actual[y] = dates[y] * tick if y in dates else earliest
        assert actual[y] >= earliest
        for z in succ[y]:
            left[z] -= 1
            if left[z] == 0:
                ready.append(z)
    assert actual.keys() == pred.keys() and dates.keys() <= actual.keys()
    assert all(actual[x] < actual[y] for y in pred for x in pred[y])


def comparisons(key, receipt, edges, weights):
    """Cancel equal-direction payments in pairs to name local interval checks."""
    credit = {event: n for (site, n), event in receipt.items()}
    by_lane = defaultdict(list)
    for k, w in weights:
        x, y = edges[k]
        by_lane[x[0], y[0]].append((credit[x], credit[y], w))
    rows = []
    for (u, v), entries in sorted(by_lane.items()):
        positive = [[i, j, w] for i, j, w in entries if w > 0]
        negative = [[i, j, -w] for i, j, w in entries if w < 0]
        while positive and negative:
            x, y, p = positive[-1]
            a, b, q = negative[-1]
            z = min(p, q)
            assert (x - a) * (y - b) > 0
            rows.append(
                (
                    key,
                    u,
                    v,
                    min(x, a),
                    max(x, a),
                    min(y, b),
                    max(y, b),
                    z if x > a else -z,
                )
            )
            for part in (positive, negative):
                part[-1][2] -= z
                if not part[-1][2]:
                    part.pop()
        assert not positive and not negative
    return rows


def check(key, receipt, edges, pred, data):
    i, j, b, a, slope, limit, ratio = CHECKS[key[2:]]

    def stop(n):
        return receipt[131, n]

    edges = sorted(edges)
    assert len(set(edges)) == len(edges)
    # A signed sum of the actual delays has exactly four surviving endpoints.
    net = Counter()
    balance = Counter()
    pos = 0
    used = set()
    for k, w in data["weights"]:
        assert 0 <= k < len(edges) and k not in used and isinstance(w, int)
        used.add(k)
        x, y = edges[k]
        net[y] += w
        net[x] -= w
        balance[x[0], y[0]] += w
        pos += max(0, w)
    m = data["mult"]
    assert m > 0 and F(pos, m) == slope and not any(balance.values())
    assert net == Counter(
        {stop(58): b * m, stop(57): -b * m, stop(j): -a * m, stop(i): a * m}
    )
    # A strictly ordered realization at the common endpoint.
    dates = dict(zip(sorted(receipt.values()), data["dates"], strict=True))
    assert all(isinstance(v, int) and v >= 0 for v in dates.values())
    extend(pred, dates)
    delays = defaultdict(list)
    for x, y in edges:
        elapsed = dates[y] - dates[x]
        assert elapsed > 0
        delays[x[0], y[0]].append(elapsed)
    D = max(max(t) - min(t) for t in delays.values())
    ref = dates[stop(j)] - dates[stop(i)]
    late = dates[stop(58)] - dates[stop(57)]
    assert F(D, ref) == limit and F(late, ref) == ratio
    assert abs(b * ratio - a) == slope * limit
    print(
        key,
        len(pred),
        "entries",
        len(edges),
        "payments",
        len(used),
        "terms",
        limit,
        ratio,
        flush=True,
    )

    intervals = comparisons(key, receipt, edges, data["weights"])
    result = Counter()
    for _, u, v, h, k, p, q, w in intervals:
        result[receipt[v, q]] += w
        result[receipt[v, p]] -= w
        result[receipt[u, k]] -= w
        result[receipt[u, h]] += w
        assert (u, h, k) != (131, 57, 58) and (v, p, q) != (131, 57, 58)
        delta = (dates[receipt[v, q]] - dates[receipt[v, p]]) - (
            dates[receipt[u, k]] - dates[receipt[u, h]]
        )
        assert abs(delta) == D
    assert result == net and sum(abs(r[-1]) for r in intervals) == pos
    assert (len(intervals), len(balance)) == {
        "12-31": (25, 19),
        "0-31": (49, 20),
        "12-50": (121, 49),
        "14-50": (138, 52),
    }[key[2:]]
    return intervals


def main():
    raw = decompress((HERE / "dates.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    for high, low in (("12-50", "14-50"), ("12-31", "0-31")):
        _, _, b, a, s, e, r = CHECKS[high]
        _, _, d, c, v, f, q = CHECKS[low]
        assert b == d and e == f == (a - c) / (s + v)
        assert r == q == (a - s * e) / b == (c + v * e) / b
    rows = []
    seen = {}
    needed = set(data) | {"A/12-31", "A/0-31"}
    for label, words, row, _ in BOOK["CHAIN"]["NEXT"]["records"]():
        key = label.removeprefix("plain/")
        if key not in needed:
            continue
        pred, _, receipt, edges = BOOK["TEST"]["register"]((words, row))
        rows.extend(check(key, receipt, edges, pred, data["C/" + key[2:]]))
        if key.endswith("-31"):
            # 131 and 170 can pool their signed words and mutual clock reports.
            _, mark170, mark131 = BOOK["MEET"][key]
            seen[key] = (words[131], words[170], mark131, mark170)
        needed.remove(key)
        if not needed:
            break
    assert not needed
    header = (
        "purchase,payer,payee,payer_start,payer_end,payee_start,payee_end,coefficient"
    )
    report = "\n".join([header] + [",".join(map(str, r)) for r in sorted(rows)]) + "\n"
    target = HERE / "comparisons.csv"
    assert target.read_text() == report
    for start in "AC":
        assert seen[start + "/0-31"] == seen[start + "/12-31"]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
