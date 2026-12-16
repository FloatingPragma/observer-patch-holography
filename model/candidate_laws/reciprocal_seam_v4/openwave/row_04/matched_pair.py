"""First contact with another positive on the 7451 opening. One unobserved sweep."""

import json
import sys
from collections import defaultdict
from hashlib import sha256
from math import hypot, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import expm_multiply

from ...dynamics import RATE, Sector

OUT = Path(__file__).with_suffix(".json")
SURVEY = "aaef46aff042d7a78755109da44d1eaa5aafe8f3c87198f3cf062958dc66d70b"
ROUTES = "b7f5da02f8772daba1a09d2652c370ec1ac47963af4a4f2eae1f4e30b61207d4"
ROWS = "ec8a6bd68226c8947d75ffd3af94dec7e7ee5fccc08cf7a59457ebe2cdfada62"
HOMES = tuple(
    1597170000 + i for i in (7450, 7453, 7461, 7451, 7445, 7455, 7463, 7469, 7448, 7540)
)


def extract(folder):
    raw = (folder / "survey.json").read_bytes()
    paths = (folder / "routes.json").read_bytes()
    assert sha256(raw).hexdigest() == SURVEY and sha256(paths).hexdigest() == ROUTES
    survey = json.loads(raw)
    assert json.loads(paths)["source"] == SURVEY
    route = json.loads(paths)["rows"][5]
    assert route["start"] == HOMES[3] and route["induced"] == [list(HOMES[8:])]
    assert tuple(route["guide"]) == HOMES[:9]
    return dict(
        manifests=[survey["manifest"], survey["current"]],
        survey=SURVEY,
        routes=ROUTES,
        rows=[r for r in survey["rows"] if r[0] in HOMES],
    )


def guide(data, bias, same):
    assert (
        sha256(json.dumps(data["rows"], separators=(",", ":")).encode()).hexdigest()
        == ROWS
    )
    labels = {u: {-3: 5, 0: 4, 1: 1}[q] for u, n, q, _ in data["rows"] if n == 1}
    if not same:
        labels[HOMES[9]] = 2
    directed = {
        (u, v): (k, f)
        for u, _, _, links in data["rows"]
        for v, _, k, f in links
        if k and v in HOMES
    }
    assert all(directed[v, u] == (k, -f) for (u, v), (k, f) in directed.items())
    edges = sorted(
        (e for e in directed if HOMES.index(e[0]) < HOMES.index(e[1])),
        key=lambda e: directed[e][0],
    )
    return Sector(
        edges, labels, [directed[e][1] + bias * (e == HOMES[:2]) for e in edges]
    )


def amplitudes(s, returns=1):
    """Keep both orderings coherently within each terminal load/charge word."""
    v = s.launch()
    m = len(v)
    for layer in s.layers * returns:
        h = diags(s.electric + len(layer) * RATE, format="csr")
        for k in layer:
            h -= csr_matrix(
                (np.full(m, RATE), (np.arange(m), s.swaps[k])), shape=(m, m)
            )
        v = expm_multiply(-1j * h, v)
    out = defaultdict(lambda: np.zeros(2, complex))
    order = [s.owners.index(u) for u in HOMES]
    for z, w in zip(v, s.words, strict=True):
        word = tuple(w[j] for j in order)
        key = tuple(1 if x == 2 else x for x in word)
        out[key][int(word[key.index(1)] == 2)] += z
    return out


def later(data, bias):
    opposite = amplitudes(guide(data, bias, False), 3)
    equal = amplitudes(guide(data, bias, True), 3)
    a = b = error = 0.0
    for w, (x, y) in opposite.items():
        assert abs(x + y - equal[w][0]) < 1e-12
        n = abs(x) ** 2 + abs(y) ** 2
        if w[9] == 1:
            a += abs(equal[w][0]) ** 2
            b += n
        error += (n - abs(x + y) * abs(x - y)) / 2
    return dict(
        later_same=round(float(a), 12),
        later_opposite=round(float(b), 12),
        later_joint_error=round(float(error), 12),
        later_error_floor=round((1 - sqrt(1 - 4 * (a - b) ** 2)) / 2, 12),
    )


def replay(data, bias):
    a = amplitudes(guide(data, bias, False))
    equal = amplitudes(guide(data, bias, True))
    collision = forward = total = 0.0
    for w, (x, y) in a.items():
        assert abs(x + y - equal[w][0]) < 1e-12
        m = abs(x) ** 2 + abs(y) ** 2
        total += m
        if w[9] == 1:
            assert abs(y) < 1e-12
        else:
            assert abs(y - 1j * x) < 1e-12
            if m > 1e-24:
                assert w[8] == 1 and (w[0] == 1 or w[3] == 1)
            collision += m
            if w[0] == 1:
                forward += m
    assert abs(total - 1) < 1e-12
    return dict(
        bias=bias,
        **later(data, bias),
        collision=round(float(collision), 12),
        at_7450_and_7448=round(float(forward), 12),
    )


def result(data):
    omega = hypot(RATE, 16 / 216)
    p = (RATE * sin(omega) / omega) ** 2
    return dict(
        source=data,
        replay=[replay(data, i) for i in (0, 1)],
        error=dict(
            order=0,
            unread_order=p / 2,
            mixed_sharp=p / 6,
            mixed_local=p * (1 - 1 / sqrt(2)) / 3,
            mixed_joint=0,
        ),
    )


if __name__ == "__main__":
    data = (
        extract(Path(sys.argv[1]))
        if len(sys.argv) > 1
        else json.loads(OUT.read_text())["source"]
    )
    OUT.write_text(json.dumps(result(data), indent=2) + "\n")
