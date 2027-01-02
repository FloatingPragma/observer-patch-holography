"""Reconstruct the positive boundary distribution from signed reports. See MOMENTS.md."""

from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DIGEST = "f2f965cd94a2241983f40942a965684d05227d704af7644717812fe7f53fb6b0"


def read(survey, rev, links, inner, rim):
    signed, reports = survey
    assert [r[0] for r in signed] == sorted(rim)
    assert [r[0] for r in reports] == sorted(inner)
    net, w = Counter(), Counter()
    out = into = 0
    for v, book in signed:
        order = sorted(links[v], reverse=rev)
        for byte in bytes.fromhex(book):
            k = byte % 8
            assert k < 6
            if k < 3:
                u = links[v][k]
                if u in inner:
                    into += 1
                    net[v] -= 1
                    w[u] -= 1
            elif order[k - 3] in inner:
                out += 1
                net[v] += 1
                w[v] += 1
    for u, first, after in reports:
        assert 0 <= first < 3 and 0 <= after < 3
        for step in range((after - first) % 3):
            w[u] += 1
            w[links[u][(first + step) % 3]] -= 1
    assert sum(w.values()) == out - into
    return (out, into), net, w


def sweep(w, links, inner, rim):
    """Solve the grounded system with exact fractions. Check every original equation."""
    rows = {u: {u: Q(3), **{v: Q(-1) for v in links[u] if v in inner}} for u in inner}
    rhs = {u: Q(w.get(u, 0)) for u in inner}
    order = []
    while rows:
        u = min(rows, key=lambda k: (len(rows[k]), k))
        r = rows.pop(u)
        pivot = r.pop(u)
        assert pivot > 0
        order.append((u, r, pivot))
        for v, a in r.items():
            assert rows[v].pop(u) == a
            rhs[v] -= a * rhs[u] / pivot
            for j, b in r.items():
                rows[v][j] = rows[v].get(j, 0) - a * b / pivot
    z = {}
    for u, r, pivot in reversed(order):
        z[u] = (rhs[u] - sum(a * z[v] for v, a in r.items())) / pivot
    assert all(
        3 * z[u] - sum(z.get(v, 0) for v in links[u]) == w.get(u, 0) for u in inner
    )
    result = {v: w.get(v, 0) + sum(z.get(u, 0) for u in links[v]) for v in rim}
    assert sum(result.values()) == sum(w.values())
    return result


def harmonic(x):
    a, b = x
    return 1, a, b, a * a - 3 * b * b, a * b


def moments(w, X):
    return tuple(sum(n * harmonic(X[u])[k] for u, n in w.items()) for k in range(5))


def difference(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def identify(delta, inner, X):
    points = {u: harmonic(X[u]) for u in inner}
    matches = [
        (a, b)
        for a in inner
        for b in inner
        if a != b and difference(points[b], points[a]) == delta
    ]
    (move,) = matches
    return move


def check():
    raw = decompress((HERE / "moments.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    R = run_path(str(HERE / "radial.py"))
    _, links, _, _, _ = R["read"]()
    G = R["G"]
    X, _, _, _ = G["disk"](links)
    plan = run_path(str(HERE / "acquire_profiles.py"))
    _, _, centres, cases = plan["design"](G, links)
    inner = centres | {v for u in centres for v in links[u]}
    rim = {v for u in inner for v in links[u]} - inner
    assert len(inner) == 145 and len(rim) == 50 and inner | rim <= X.keys()
    assert all(links[v].count(u) == 1 for u in inner for v in links[u])
    for u in inner:
        assert all(
            3 * a == sum(harmonic(X[v])[j] for v in links[u])
            for j, a in enumerate(harmonic(X[u]))
        )

    observations = []
    for rev, (flag, surveys) in zip((False, True), json.loads(raw), strict=True):
        assert rev == flag and surveys.keys() == cases.keys() | {"inside"}
        observations.append(
            {k: read(row, rev, links, inner, rim) for k, row in surveys.items()}
        )
    data, other = observations
    assert data == other
    base = data["north"]
    assert all(data[k] == base for k in ("none", "south", "all"))
    assert base[0] == (4114, 3927)
    assert sorted(n for n in base[1].values() if n < 0) == [-2] * 3 + [-1] * 3
    assert data["control"][0] == (4174, 3988)
    assert {
        v: (base[1][v], data["control"][1][v])
        for v in rim
        if base[1][v] != data["control"][1][v]
    } == {1322: (5, 6), 1338: (4, 3), 1860: (5, 4)}
    measured = {k: moments(row[2], X) for k, row in data.items()}
    move = identify(difference(measured["inside"], measured["north"]), inner, X)
    print("Inferred move", move, "of", len(inner) * (len(inner) - 1))
    print("Five moments", measured["north"], measured["inside"], measured["control"])
    assert move == (1739, 1574)
    assert measured["north"] == (187, -466, -42, -2360, -336)
    assert measured["control"] == (186, -474, -36, -2316, -288)
    # Only now compare all 50 reconstructed weights with the laboratory inputs.
    for key in ("north", "inside", "control"):
        w = data[key][2]
        mass = sweep(w, links, inner, rim)
        assert min(mass.values()) > 0 and moments(mass, X) == measured[key]
        print(key, data[key][0], float(min(mass.values())), float(max(mass.values())))
        q = Counter(plan["funding"](links, centres, cases["north"], key == "control"))
        if key == "inside":
            q[1739] -= 1
            q[1574] += 1
        assert mass == sweep({u: q[u] for u in inner}, links, inner, rim)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
