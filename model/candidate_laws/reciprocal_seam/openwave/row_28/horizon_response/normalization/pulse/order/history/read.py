"""One receiver's transcript. Compatible information at successive stops."""

import json
from pathlib import Path
import sympy as sy
from ......record_ball.recovery.vacuum.ray.first.contrast import read as signal

HERE = Path(__file__).resolve().parent
F = signal.first
Q = sy.Rational


def enclosure(low, high, scale=10**10):
    assert 0 < low <= high
    left = int(scale * low)
    right = int(scale * high) + 1
    assert right == left + 1
    return [left / scale, right / scale]


def response(v, j, d, n):
    a = v[:n, :n].inv()
    b = v[: n + 1, : n + 1].inv()
    assert max(map(abs, [*a, *b])) < 10**6
    assert max(map(abs, d)) < 1 and max(map(abs, j)) < 10
    y = a * d[:n, :]
    e = d[: n + 1, :]
    h = j[: n + 1, :n] * y
    assert max(map(abs, h)) < 100
    D = d[:n, :].dot(y)
    D2 = e.dot(b * e)
    c = h.dot(b * e)
    k = h.dot(b * h)
    err = Q(1, 10**16)
    assert err < min(D, D2, abs(c), k)
    assert abs(c) < 1

    def scores(s):
        fst = [(D + i) ** 2 / (D + i + s) / 8 for i in (-err, err)]
        snd = [(D2 + i - (abs(c) - i) ** 2 / (k + i + 4 * s)) / 8 for i in (-err, err)]
        return fst, snd

    x, y = scores(0)
    assert y[0] > x[1] and y[1] < (D2 - err) / 8
    out = dict(
        first=enclosure(*x),
        second_alone=enclosure((D2 - err) / 8, (D2 + err) / 8),
        together=enclosure(*y),
    )
    if n == 4:
        assert y[0] > 2 * x[1]
    else:
        assert y[1] < 2 * x[0]
        left, right = Q(19465, 10**7), Q(19466, 10**7)
        assert scores(left)[1][1] < 2 * scores(left)[0][0]
        assert scores(right)[1][0] > 2 * scores(right)[0][1]
        out["variance_to_double"] = [float(left), float(right)]
    return out


def audit(c, edges, loops, row):
    f = row["face"]
    _, t, d = F.lab(c, edges, loops, row["owner"], f, row["seam"], 8)
    g = c.T * c
    j = 18 * F.brackets(g, f, 8)
    v = signal.moments(g, f, 9)
    err = 9 * Q(signal.K + 1, signal.S)
    lo, hi = (v + i * sy.eye(9) for i in (-err, err))
    assert all(lo[:m, :m].det() > 0 for m in range(1, 10))
    pair = response(v, j, d, t + 2)
    stream = []
    for n in (5, 7, 9):
        # Unique commuting combination with last coefficient one.
        assert j[: n - 1, : n - 1].det() != 0
        (q,) = j[:n, :n].nullspace()
        assert q[-1] == 1 and (j[:n, :n] * q).is_zero_matrix
        e = d[:n, :]
        a, b = lo[:n, :n], hi[:n, :n]
        sig = e.dot(q) ** 2
        low, high = (sig / q.dot(w * q) / 8 for w in (b, a))
        any_lo, any_hi = (e.dot(w.inv() * e) / 8 for w in (b, a))
        assert high < any_lo
        # Finite pointer with added position variance equal to that of the signal.
        if n == 5 and t == 2:
            assert low / 2 > 2 * Q(str(pair["first"][1]))
        if n == 7 and t == 3:
            assert low / 2 > 3 * Q(str(pair["first"][1]))
        if n == 7:
            mid = any_hi
        if n == 9:
            assert low / 2 > 2 * mid
        stream.append(
            dict(
                count=n - 2,
                coefficients=list(map(str, q)),
                commuting=enclosure(low, high),
                entire=enclosure(any_lo, any_hi),
            )
        )
    return dict(
        owner=row["owner"], seam=row["seam"], first_count=t, meters=pair, checks=stream
    )


def record():
    rec = F.record()
    assert rec == json.loads((F.HERE / "record.json").read_bytes())
    edges, loops, inc = F.ground.setup()
    c = sy.Matrix(inc.tolist())
    return dict(
        release=rec["release"],
        manifest_sha256=rec["manifest_sha256"],
        chart_sha256=rec["chart_sha256"],
        receivers=[audit(c, edges, loops, row) for row in rec["receivers"]],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(record(), indent=2))
