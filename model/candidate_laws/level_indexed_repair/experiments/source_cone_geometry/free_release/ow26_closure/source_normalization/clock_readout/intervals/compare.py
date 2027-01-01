"""Audit the signed returns and bound their spread using integer witnesses."""

from collections import Counter, defaultdict, deque
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FORECAST = run_path(str(HERE / "predict.py"))
LAB, W = FORECAST["LAB"], FORECAST["W"]


def unpack(shot, roster):
    """Start from the single grant. Use no forecast to find the next recipient."""
    books = {int(u): deque(bytes.fromhex(tape)) for u, tape in shot["books"].items()}
    own = LAB["measured"](shot["close"], W, roster)
    assert own == bytes(books.get(W, ()))
    path = [W]
    while books.get(path[-1]):
        u = path[-1]
        tag, door = divmod(books[u].popleft(), 8)
        assert door < 3 and not tag & 16
        v = roster[str(u)]["doors"][door]
        assert books.get(v)
        other, slot = divmod(books[v].popleft(), 8)
        assert tag == other and 3 <= slot < 6
        assert roster[str(v)]["incoming"][slot - 3] == u
        path.append(v)
    assert not any(books.values())
    return tuple(path), own


def observed():
    expected = FORECAST["predict"]()
    early, late = HERE.parent / "sealed.json.gz", HERE / "later.json.gz"
    assert sha256(decompress(early.read_bytes())).hexdigest() == (
        "fc1264be3c77f1870260108a27bfc10fa319ba7ac5d3efe299baf58844c2f196")
    assert sha256(decompress(late.read_bytes())).hexdigest() == (
        "64f7630796b9925ef9c8d9b7b7142ea32b09413429e9d70171107e1b3f9e90c7")
    first, rest = LAB["load"](early), LAB["load"](late)
    assert first["visitor"] == W and first["cases"].keys() == rest["cases"].keys()
    assert first["roster"].keys().isdisjoint(rest["roster"])
    roster = first["roster"] | rest["roster"]
    paths, trips = {}, {}
    for key, case in first["cases"].items():
        assert len(case["shots"]) == 17 and len(rest["cases"][key]) == 58
        for i, shot in enumerate(case["shots"] + rest["cases"][key], 1):
            p, own = unpack(shot, roster)
            paths[key, i] = p
            marks = [j for j, u in enumerate(p) if u == W]
            # The first grant stays at W. Each subsequent grant ends
            # with one unmatched launch, after its complete excursions.
            assert len(own) == 2*(len(marks)-1) + int(i > 1)
            assert (p == (W,)) == (i == 1)
            if i > 1:
                assert own[-1] < 3 and p[-1] != W
            for m, (a, b) in enumerate(pairwise(marks), 1):
                trips[key, i, m] = p[a:b+1]
                issue, receipt = own[2*m-2:2*m]
                assert issue < 3 and 3 <= receipt < 6
                assert roster[str(W)]["doors"][issue] == p[a+1]
                assert roster[str(W)]["incoming"][receipt-3] == p[b-1]
    assert len(paths) == 1125 and paths == expected
    assert FORECAST["digest"](paths) == (
        "ae9043ef6775aee4bfa018024030a87e270fadccd9c267e25430dbcbda152432")
    assert sum(len(p)-1 for p in paths.values()) == 30793
    assert Counter(k for k, _, _ in trips) == {k: 95 for k in first["cases"]}
    assert len(set(trips.values())) == 128
    return trips


def steps(p, memory):
    return Counter(p[max(0, i-memory):i+1] for i in range(1, len(p)))


def contrast(trips):
    # The donor-only label in the original panel ends with a space.
    a = trips["blank", 18, 1]
    b = trips["donor 2 plus ", 9, 1]
    c = trips["0", 24, 2]
    d = trips["12", 24, 1]
    assert [len(p)-1 for p in (a, b, c, d)] == [12, 74, 6, 8]
    for memory in (2, 3):
        left = steps(a, memory) + steps(b, memory)
        right = steps(c, memory) + steps(d, memory)
        assert (right <= left) == (memory == 2)
        assert left.total() - right.total() == 72


def comparisons(trips):
    """Price assumptions and permitted information about the two ends of a trip."""
    for last, count in ((17, 21), (23, 35), (24, 38), (75, 128)):
        routes = {p for (_, i, _), p in trips.items() if i <= last}
        assert len(routes) == count
        yield f"through{last}", routes, 2, 0
    for memory in range(3, 7):
        yield f"history{memory}", routes, memory, 0
    for memory, most in ((2, 4), (3, 3), (4, 1)):
        for depth in range(1, most + 1):
            yield f"history{memory}-ends{depth}", routes, memory, depth
    for j, key in enumerate(sorted({k for k, _, _ in trips})):
        selected = {p for (k, _, _), p in trips.items() if k == key}
        yield f"single{j}", selected, 2, 1


def matrix(routes, memory, depth):
    if depth is None:
        groups, ordered = zip(*routes, strict=True)
    else:
        ordered = sorted(routes, key=lambda p: (len(p), p))
        groups = [(p[:depth+1], p[-depth-1:]) for p in ordered]
    rows = [steps(p, memory) for p in ordered]
    columns = sorted(set().union(*rows))
    return rows, columns, groups


def vector(tokens, length, default):
    result = [default] * length
    used = set()
    for token in tokens:
        j, value = map(int, token.split(":"))
        assert 0 <= j < length and j not in used
        used.add(j)
        result[j] = value
    return result


def certify(problem, line):
    """Match an attainable spread with a sum of within-group differences."""
    name, routes, memory, depth = problem
    rows, columns, groups = matrix(routes, memory, depth)
    return certify_rows(name, rows, columns, groups, line)


def certify_rows(name, rows, columns, groups, line):
    prices, weights = line.split("|")
    label, unit, *entries = prices.split()
    den = int(unit)
    assert label == name and den > 0
    values = vector(entries, len(columns), den)
    assert min(values) >= den
    costs = dict(zip(columns, values, strict=True))
    coeff = vector(weights.split(), len(rows), 0)

    durations = defaultdict(list)
    balance, residual = Counter(), Counter()
    for row, group, w in zip(rows, groups, coeff, strict=True):
        durations[group].append(sum(costs[t]*n for t, n in row.items()))
        balance[group] += w
        for t, n in row.items():
            residual[t] += w*n
    attained = max(max(times)-min(times) for times in durations.values())
    assert not any(balance.values()) and min(residual.values()) >= 0
    positive = sum(w for w in coeff if w > 0)
    if attained:
        assert positive > 0 and positive*attained == den*sum(residual.values())
    else:
        assert not any(coeff)
    return Fraction(attained, den)


def check():
    trips = observed()
    contrast(trips)
    lines = (HERE / "witnesses.txt").read_text(encoding="ascii").splitlines()
    result = {}
    for problem, line in zip(comparisons(trips), lines, strict=True):
        result[problem[0]] = certify(problem, line)
    assert list(result.values())[:16] == [
        0, 0, 36, 80, 66, 55, 55, 0, 42, 42, 20, 0,
        Fraction(68, 3), Fraction(68, 3), 0, 0,
    ]
    assert [result[f"single{j}"] for j in range(15)] == [
        31, 12, 40, 25, 15, 41, 33, 30, 30, 25, 42, 25, 25, Fraction(100, 3), 40,
    ]
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for label, spread in check().items():
        print(label, spread)
