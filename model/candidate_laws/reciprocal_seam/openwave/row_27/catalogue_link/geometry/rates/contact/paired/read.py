"""Change the display at fixed launch energy and fixed stock response."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from mpmath import iv
from .. import read as c

HERE = Path(__file__).resolve().parent
pump = c.pump
P = (6, -2)
R = (-1, 5)


def tickets(first, second):
    def minus(word):
        return tuple(-x for x in word)

    positive = (first, first, second, minus(second))
    negative = tuple(map(minus, positive))
    assert {abs(i + j) for i, j in positive} == {4}
    return positive, negative


def direct(p, C, A, u):
    drive = u[0] * C[:, 8] + u[1] * C[:, 5]
    out, _ = pump.step(p, list(map(Q, drive)), [Q(0)] * C.cols)
    for j, t in enumerate(p["taps"]):
        if j == 7 or {t[0], t[3]}.intersection(pump.BASE + i for i in c.OBSERVERS):
            assert min(p["left"][j], p["right"][j]) >= 0 and not drive[j]
            assert out[j] == -(C[j, :] * A.inv() * C.T * drive)[0] / 9
    assert out[7] / 54 == sum(u) * c.P
    return drive, out


def receive(p, reply, out, amount):
    stations = []
    for i in c.OBSERVERS:
        owner = pump.BASE + i
        u, v = (c.s.vectors(p, e, owner) for e in (out, reply))
        assert sum(u) == sum(v) == 0 and v == [Q(1, 171), 0, -Q(1, 171)]
        norm = sum(x * x for x in u)
        dot = sum(x * y for x, y in zip(u, v, strict=True)) / norm
        area = (u[0] * v[1] - u[1] * v[0]) / norm
        stations.append(
            dict(
                owner=owner,
                first=list(map(str, u)),
                unit_reply=list(map(str, v)),
                dot=str(dot),
                area=str(area),
                turn=c.bounds(iv.sqrt(3) * c.a(area) * amount),
                lag=c.bounds(2 * c.a(dot) * amount),
            )
        )
    return stations


def run(full=False):
    raw = (c.HERE / "readings.json").read_bytes()
    data = json.loads(raw)
    if full:
        assert c.run(True) == data
    p, C, A = pump.chart()
    assert (p["ids"][8], p["ids"][5]) == (77347, 77340)
    owners = set(
        json.loads((pump.ledger.HERE / "readings.json").read_bytes())["cut"]["owners"]
    )
    _, words = pump.circuits(p, C, owners, extra=(5,))
    back, _ = pump.step(p, [Q(j == 7) for j in range(C.rows)], [Q()] * C.cols)
    codes = [tickets(P, R), tickets(R, P)]
    assert Counter(sum(codes[0], ())) == Counter(sum(codes[1], ()))
    assert all(
        Counter(map(sum, codes[0][i])) == Counter(map(sum, codes[1][i])) for i in (0, 1)
    )
    src = [(Q(m, 3) + n, -2 * Q(m), w) for m, n, w in pump.MIX]
    _, single = c.predicted(src)
    current = single * iv.sin(4 * c.a(c.P)) / iv.sin(c.a(c.P)) / 2
    assert current > 0
    trials = []
    for code in codes:
        signals = [direct(p, C, A, t) for t in code[0]]
        assert all(w.dot(w) == 256 for w, _ in signals)
        out = [sum(e[j] for _, e in signals) / 4 for j in range(C.rows)]
        trials.append(
            dict(
                positive=[list(z) for z in code[0]],
                stations=receive(p, back, out, current),
            )
        )
    for a, b in zip(*[t["stations"] for t in trials], strict=True):
        assert a["lag"][1] < 0 < b["lag"][0]
        assert a["turn"][0] * b["turn"][0] < 0
    _, null = direct(p, C, A, (1, -1))
    assert not null[7]
    assert all(any(c.s.vectors(p, null, pump.BASE + i)) for i in c.OBSERVERS)
    return dict(
        release=data["release"],
        run=data["run"],
        manifest_sha256=data["manifest_sha256"],
        parent_sha256=sha256(raw).hexdigest(),
        face_77340=words[-1],
        quadratic_work="64/9",
        write=c.bounds(current),
        first_changed_component=c.bounds(current / 171),
        codes=trials,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.full)
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_bytes())
        print("Verified equal work, equal replies and both display reversals.")
    else:
        print(json.dumps(result, indent=2))
