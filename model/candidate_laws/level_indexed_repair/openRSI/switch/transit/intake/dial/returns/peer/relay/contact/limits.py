"""Sharp bounds at 170 from eleven books and checked integer witnesses."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "reports.py"))
Z = R["Z"]
W = run_path(str(HERE / "waiting.py"))
B = run_path(str(HERE / "bridge.py"))
AREA = W["READERS"]
STOPS = B["STOPS"]
LEGS = {(170, 131), (131, 96)}
OMIT = {
    ((x, a), (y, b)) for x, y in LEGS for a, b in zip(STOPS[x], STOPS[y], strict=True)
}
DIGEST = "72751427576b68e7694ec65e1d5c929359e809c326461304e1e5fe999ebe0e87"
G = W["equation"]((170, 20), (170, 23))
H = W["equation"]((170, 23), (170, 35))
PLUS = W["plus"]
EPS = (0, 0)


def rows(w, r):
    mail = defaultdict(deque)
    ready = deque(w)
    pos = Counter()
    credit = {u: r["start"][str(u)][0] for u in AREA}
    past = {u: frozenset() for u in w}
    before = {}
    while ready:
        u = ready.popleft()
        while pos[u] < len(w[u]):
            i = pos[u]
            inc, v = w[u][i]
            if inc:
                if not mail[v, u]:
                    break
                past[u] |= mail[v, u].popleft()
            if inc and u in AREA:
                credit[u] += 1
                if i + 1 == len(w[u]) or not w[u][i + 1][0]:
                    key = (u, credit[u])
                    before[key] = past[u]
                    past[u] = frozenset({key})
            if not inc and v != r["sink"]:
                if not mail[u, v]:
                    ready.append(v)
                mail[u, v].append(past[u])
            pos[u] += 1
    assert all(pos[u] == len(w[u]) for u in w) and not any(mail.values())
    # Index each timed close and retain only the latest incomparable parents.
    past = {}
    epoch = {}
    edges = set()
    for j, (y, parents) in enumerate(before.items()):
        p = 0
        for x in parents:
            p |= past[x]
        for x in parents:
            if p & (1 << epoch[x]):
                continue
            edges.add((x, y))
        past[y] = p | sum(1 << epoch[x] for x in parents)
        epoch[y] = j
    return edges, set(before), past, epoch


def filter_edges(es, mode):
    if mode == "six":
        return [e for e in es if e[:2] not in OMIT]
    if mode == "pair":
        return [e for e in es if (e[0][0], e[1][0]) not in LEGS]
    assert mode == "all"
    return es


def gaps(dates):
    a, b, c = (dates[170, i] for i in STOPS[170])
    assert 0 < b - a and 0 < c - b
    return b - a, c - b


def verify(k, w, r, claims):
    edges, nodes, past, epoch = rows(w, r)
    assert EPS not in nodes
    all_edges = W["arrows"](w, r, AREA)
    es = [e for e in all_edges if len(e[-1]) <= 1]
    assert OMIT <= {e[:2] for e in es}
    strict = Z["existence"](w, r, [e[:2] for e in all_edges], "168", AREA)
    assert strict.keys() == nodes and all(strict[x] < strict[y] for x, y in edges)
    assert gaps(strict) == (4, 26)

    def positive(term):
        u, i, v, j, z = term
        x, y = (u, i), (v, j)
        assert z > 0 and past[y] & (1 << epoch[x])
        return W["equation"](x, y), z

    def check(limit, labels):
        dates = dict(zip(sorted(nodes), limit, strict=True))
        assert all(type(i) is int for i in limit)
        assert all(dates[x] <= dates[y] for x, y in edges)
        spans = defaultdict(list)
        for (a, b), label in labels.items():
            spans[label].append(dates[b] - dates[a])
        spread = max(max(values) - min(values) for values in spans.values())
        return (*gaps(dates), spread)

    for mode in ("six", "pair", "all"):
        kept = filter_edges(es, mode)
        labels = {e[:2]: W["kind"](e) for e in kept}
        assert len(labels) == len(kept)
        basis = W["build"](kept)
        if mode == "all" and k != "75":
            assert not W["reduce"](W["B"], basis)
            result = [F(13, 2)]
        else:
            result = []
            for s, (m, p, terms, limit) in zip((1, -1), claims[mode], strict=True):
                assert s * m > 0 and terms
                target = PLUS({x: m * v for x, v in H.items()}, G, -p)
                for term in terms:
                    row, z = positive(term)
                    target = PLUS(target, row, -z)
                assert not W["reduce"](target, basis)
                g, h, d = check(limit, labels)
                assert d == 0 and m * h == p * g
                result.append(F(p, m))
            assert result[0] < F(13, 2) < result[1]
        print(k, mode, "ratio", *result, flush=True)
        if mode == "six":
            i, j, t = B["entries"](w, r, 170, STOPS[170])
            first = Counter(w[170][i:j])
            second = Counter(w[170][j:t])
            assert len(first) == 6 and set(second) == set(first)
            assert set(first.values()) == {1} and sorted(second.values()) == [
                2,
                4,
                4,
                4,
                5,
                5,
            ]
            assert (result[0] < 4) == (k == "75")
            assert result[0] >= 5 or k == "75"
        if mode == "pair" or (k == "75" and mode == "six"):
            assert result[0] < 4 < result[-1]
            continue
        m, a, b, terms, limit = claims[mode + "4"]
        assert m > 0 and a + 4 * b > 0
        target = PLUS(PLUS({EPS: m}, G, -a), H, -b)
        orders = 0
        for term in terms:
            if len(term) == 5:
                row, z = positive(term)
                orders += 1
            else:
                u, i, v, j, s, ell, t, n, z = term
                x = ((u, i), (v, j))
                y = ((s, ell), (t, n))
                assert z > 0 and labels[x] == labels[y]
                row = PLUS({EPS: 1}, W["compare"](x, y))
            target = PLUS(target, row, -z)
        assert orders and not target
        g, h, d = check(limit, labels)
        assert h == 4 * g and m * d == a * g + b * h
        print(k, mode, "spread above", F(a + 4 * b, m), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = decompress((HERE / "limits.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    assert set(data) == {"base", "33", "54", "75"}
    for name, word, source, _ in R["books"](False, set(data)):
        verify(name, word, source, data.pop(name))
    assert not data
