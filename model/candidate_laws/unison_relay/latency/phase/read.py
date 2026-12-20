"""Compare a phase reversal with the same start and the same draw streams."""

from collections import Counter
import json
import numpy as np
from ....unison_reply import front, packet
from ... import trace
from . import runs


def tag(arm, origin, stop):
    i, t, h = arm
    words = front._words(i)
    a = origin
    path = []
    for k in range(stop):
        j = 0
        while j < 3:
            b = int(t["lab"][k, a, j])
            w = int(words[k, a, j])
            if w // 27 != w // 3 % 3:
                path.append([k + 1, a, b, w])
                j = list(t["lab"][k, b]).index(a)
                a = b
            j += 1
        if k < stop - 1 and h[k, a]:
            raise ValueError("prior read")
    return path, a


def check(ref, trial, a, event):
    i, t, h = ref
    u, v, g = trial
    k = event["write"]
    path, det = tag(ref, a, k)
    if not any(
        row[0] == k and sorted(row[1:3]) == event["homes"] and row[3] in (22, 58)
        for row in path
    ):
        raise ValueError("different carrier")
    for key in ("initial_loads", "ballots", "neighbors", "faces", "partners"):
        if i[key] != u[key]:
            raise ValueError("different start")
    w, x = front._words(i), front._words(u)
    np.testing.assert_array_equal(w[:k], x[:k])
    for key in t:
        np.testing.assert_array_equal(t[key][:k], v[key][:k])
    delta = h[:k] - g[:k]
    sign = int(delta[-1, det])
    delta[-1, det] = 0
    if np.any(delta) or abs(h[k - 1, det]) != 1 or abs(g[k - 1, det]) != 1:
        raise ValueError("different sign before detection")
    p = [float(trace.probabilities(ref, j, origin=a)[k - 1, det]) for j in (0, 2)]
    if sign and sign * (p[0] - p[1]) <= 0:
        raise ValueError("wrong direction")

    mesh = front.field.layout(i)
    f = front._gains(mesh, w, t["lab"])
    other = front._gains(mesh, x, v["lab"])
    n = min(len(h), len(g))

    def onset(a, b, tol=0):
        diff = np.abs(a[k:n] - b[k:n]).reshape(n - k, -1)
        idx = np.flatnonzero((diff > tol).any(axis=1))
        return int(k + idx[0] + 1) if len(idx) else None

    change = dict(
        sign=bool(sign),
        order=onset(t["lab"], v["lab"]),
        later_sign=onset(h, g),
        current=onset(f, other),
        electric=onset(t["close"], v["close"], 1e-10),
        rings=onset(t["rate"], v["rate"], 1e-10),
        duration=len(h) != len(g),
    )
    if change["order"] != k + 1:
        if not (
            len(h) == len(g)
            and np.array_equal(w, x)
            and np.array_equal(h[k:], g[k:])
            and all(np.array_equal(t[q], v[q]) for q in t)
        ):
            raise ValueError("response without order change")
    moves = []
    if change["current"] == k + 1:
        df = other[k] - f[k]
        np.testing.assert_allclose(
            v["close"][k] - t["close"][k], df, atol=1e-11, rtol=0
        )
        moves = [[int(e), int(f[k, e]), int(other[k, e])] for e in np.flatnonzero(df)]
    return dict(
        origin=a,
        path=path,
        detector=det,
        write=k,
        probabilities=p,
        signs=[int(h[k - 1, det]), int(g[k - 1, det])],
        writes=[len(h), len(g)],
        first_transfers=moves,
        change=change,
    )


def report():
    cases = {}
    totals = Counter()
    for (key, event, a, ref), (name, arm) in zip(
        runs.references(), runs.load(), strict=True
    ):
        if key != name:
            raise ValueError("mismatched pair")
        row = check(ref, arm, a, event)
        cases[key] = row
        totals.update({k: int(bool(v)) for k, v in row["change"].items()})
    return dict(
        receipts=packet.digest(runs.BOOK),
        reruns=len(cases),
        totals=dict(totals),
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
