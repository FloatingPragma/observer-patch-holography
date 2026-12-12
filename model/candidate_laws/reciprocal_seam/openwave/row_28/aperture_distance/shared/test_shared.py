"""Independent face recurrence from the same electric launches."""

from fractions import Fraction as F
import json
from itertools import combinations
from . import read as r


def test_replay():
    got = r.record()
    assert json.loads(json.dumps(got, default=str)) == json.loads(
        (r.HERE / "record.json").read_bytes()
    )
    assert got["wrong_19"] == got["check"]
    assert got["maximum_coefficient_error"] < F(1, 25)


def test_faces():
    _, cols, n, *_ = r.f.pilot.geometry()
    sides = r.f.pilot.signs(cols)
    archive = json.loads((r.HERE / "record.json").read_bytes())["panels_and_common"]
    for k, (_, raw) in archive.items():
        q = {int(k): F(1)}
        prev = q.copy()
        measured = []
        for t in range(1, 7):
            nxt = {}
            for j, col in enumerate(cols):
                s = sum(
                    q.get(j, 0) - q.get(i, 0) for e in col for i in sides[e] if i != j
                )
                x = 2 * q.get(j, 0) - prev.get(j, 0) - F(2, 3 * n[j]) * s
                if x:
                    nxt[j] = x
            if t >= 4:
                measured.extend(nxt.get(i, 0) - q.get(i, 0) for i in r.PAIR)
            prev, q = q, nxt
        assert list(map(F, raw)) == measured
    shared = [list(map(F, w[:4])) for _, w in archive.values()]
    gap = min(
        max(abs(x - y) for x, y in zip(a, b, strict=True))
        for a, b in combinations(shared, 2)
    )
    assert gap == F(31, 5668704)
