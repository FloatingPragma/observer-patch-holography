"""Check the c2 seams with an independent receiver-to-source calculation."""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from math import lcm

import numpy as np

from . import seam_extent as s

DATA = json.loads(s.OUT.read_bytes())
TRIALS = s.inputs.load()["light"]


def test_deposit():
    assert (
        sha256(s.OUT.read_bytes()).hexdigest()
        == "f337cabf8c2e2b944bd06475fb6ec5729ac3d5056af09bd07644df32b823b262"
    )
    assert len(s.tables()) == len(DATA["rows"]) == 11161
    assert s.report(DATA["rows"], DATA["halo"]) == DATA


def adjoint(chart, trial, stop):
    """Second-order electric recurrence from the receiver, opposite face winding."""

    # R_{-1}=R_0=receiver. R_n propagates a unit electric displacement n steps.
    def signed(i, j):
        return (i, j) if i < j else (j, i)

    u, v = trial["receiver"]["offsets"]
    prev = {signed(u, v): 1 if u < v else -1}
    values = [(prev, 1)]
    grid = 3 * lcm(*(d for d, col in chart))
    blocks = []
    for d, col in chart:
        divergence = defaultdict(int)
        for (a, b), c in col.items():
            divergence[a] += c
            divergence[b] -= c
        assert not any(divergence.values())
        blocks.append((2 * grid // (3 * d), col.items()))
    for _ in range(stop):
        curr, scale = values[-1]
        nxt = defaultdict(int, {e: 2 * grid * q for e, q in curr.items()})
        for e, q in prev.items():
            nxt[e] -= grid * q
        for gain, pairs in blocks:
            z = gain * sum(c * curr.get(e, 0) for e, c in pairs)
            if z:
                for e, c in pairs:
                    nxt[e] -= c * z
        prev = {e: q * grid for e, q in curr.items()}
        values.append((nxt, scale * grid))

    def response(n, i, j, q):
        row, scale = values[n]
        return F(q * (1 if i < j else -1) * row.get(signed(i, j), 0), scale)

    a, b = trial["source"]["offsets"]
    initial = trial["source"]["primary"][0]
    sharp = [response(k, a, b, initial) for k in range(1, stop + 1)]
    if not initial:
        return sharp, []
    (ring,) = [f for f in trial["faces"] if a in f and b in f]
    step = 1 if ring[(ring.index(a) + 1) % 6] != b else -1
    path = [ring[(ring.index(a) + step * k) % 6] for k in range(6)]
    assert path[-1] == b
    charges = {int(i): p[1] for i, p in trial["stock"].items()}
    assert initial == charges[a] - charges[b]
    result = sharp.copy()
    for age, k in enumerate((0, 1, 2, 3, 4, 3, 2, 1, 0)):
        i, j = path[k : k + 2]
        q = charges[j] - charges[i]
        charges[i], charges[j] = charges[j], charges[i]
        for n in range(age, stop):
            result[n] += response(n - age + 1, i, j, q)
    return sharp, result[8:]


def test_reciprocal_and_core_only():
    assert DATA["stops"] == 21 and DATA["face_radius"] == 10
    assert [r["halo_rows"] for r in DATA["trials"]] == [0, 0, 0, 0, 222, 0]
    for t, r in zip(TRIALS, DATA["trials"], strict=True):
        # A path of n−1 crossings stays within floor((n−1)/2) of one end.
        for radius, count in ((6, 13), (10, 21)):

            def read(i):
                if radius == 6:
                    assert i not in DATA["halo"]
                return s.tables()[i]

            full = s.chart(t, read, turn=-1, radius=radius)
            sharp, via = adjoint(full, t, count)
            assert list(map(str, sharp)) == r["sharp"][:count]
            assert list(map(str, via)) == r["bypass"][: count - 8]


def test_missing_face_controls():
    rows = DATA["trials"]
    assert [r["first_changed_from_ten"] for r in rows] == [3, 3, None, 3, 4, None]
    assert [r["first_changed_from_eleven"] for r in rows] == [5, 4, None, 4, 4, None]
    for k, changed in enumerate(("32/243", "7/54")):
        pos, neg, off = rows[3 * k : 3 * k + 3]
        assert pos["sharp"][:3] == ["0", "1/27", changed]
        assert pos["ten"][:3] == ["0", "1/27", "11/81"]
        assert neg["sharp"][: 3 + k] == ["0"] * (2 + k) + [("-1/486", "-1/8748")[k]]
        assert neg["ten"] == off["sharp"] == ["0"] * 21
    for t, r in zip(TRIALS, rows, strict=True):
        orig = s.light.read(t)
        np.testing.assert_allclose(
            orig["sharp_steps"],
            [float(F(q)) for q in r["ten"][:12]],
            rtol=0,
            atol=1e-12,
        )
        if r["bypass"]:
            rerun = adjoint(s.patch(t, s.faces(t))[0], t, 21)[1]
            np.testing.assert_allclose(
                [float(q) for q in rerun],
                [2 * line["midpoint"] for line in orig["records"]],
                rtol=0,
                atol=1e-12,
            )
            assert abs(float(rerun[2] - F(r["bypass"][2]))) > 0.01
