"""Checks on the delivered pair identities and joint comparison law."""

from math import log
import json

import numpy as np
import pytest

from ..chime import sphere
from . import collision as c


def test_collision_table():
    here = c.run.HERE
    summary = json.loads((here / "collision.json").read_bytes())
    assert summary["plan"] == c.run.booking.digest(here / "COLLISION_PLAN.md")
    assert summary["phase"] == c.run.booking.digest(here / "phase.json")
    phase = json.loads((here / "phase.json").read_bytes())["cases"][c.KEY]
    assert phase["active"] == summary["active"]
    released = {(r["t"], r["j"]): r for r in phase["releases"]}
    actual = expected = 0
    rows = summary["contacts"]
    assert len(rows) == len({(r["t"], r["edge"]) for r in rows}) == 157
    for row in rows:
        assert row["meeting"][0] < row["meeting"][1]
        assert all(1 <= k <= 3 for k in row["slot"])
        idx = 0
        for m in range(2):
            old = released.pop((row["t"], row["release"][m]))
            assert old["origin"] == row["origin"][m] and old["sign"] == row["sign"][m]
            assert old["p"] == pytest.approx(row["direct"][m], abs=1e-7)
            idx = 2 * idx + int(old["sign"] > 0)

        def joint(p):
            a, b = p
            return np.kron([1 - a, a], [1 - b, b])

        direct = joint(row["direct"])
        alternative = (direct + joint(row["swap"])) / 2
        actual += log(direct[idx] / alternative[idx])
        expected += direct @ np.log(direct / alternative)
    assert not released
    score = summary["log_ratio"]
    assert score["low"] > log(200) and score["low"] < actual < score["high"]
    assert (actual, expected) == pytest.approx(
        (score["actual"], score["expected"]), abs=1e-12
    )
    assert score == pytest.approx(c.comparison(rows), abs=1e-12)
    assert c.comparison([dict(r, swap=r["direct"]) for r in rows])["actual"] == 0


def test_transported_projectors():
    # Both openings meet in their first slot. One later travels as a neutral.
    here = c.run.HERE
    info, tape, h, _ = c.run.receive(c.KEY, 0, here / "phase")
    row = next(
        r
        for r in json.loads((here / "collision.json").read_bytes())["contacts"]
        if r["t"] == 1 and r["meeting"] == [724, 1048]
    )
    mesh = c.field.layout(info)
    codes = sphere._codes(info).reshape(mesh.n, -1, 3)[:, 0].astype(int)
    lab = tape["lab"][0]
    edges = {tuple(ends): n for n, ends in enumerate(mesh.pair)}

    def turn(i, j):
        e = edges[min(i, j), max(i, j)]
        z = (tape["lo"][0, e] - tape["hi"][0, e]) / np.sqrt(12)
        return c.ports.pulse(mesh.port[e], z if i < j else -z)

    def detector(i):
        slot = 1
        chain = np.eye(5)
        while slot < 3:
            j = int(lab[i, slot])
            op = turn(i, j)
            chain = op @ chain
            if codes[i, slot] // 3 % 3 != 1:
                # First-write crossing link equals the local rotation.
                chain = op @ chain
                slot = int(np.flatnonzero(lab[j] == i)[0])
                i = j
            slot += 1
        return i, c.TEST[i % 2].conj() @ chain

    i, j = row["meeting"]
    assert lab[i, 0] == j and lab[j, 0] == i
    U = turn(i, j)
    common = c.STEP @ c.field.RESET
    incoming = np.kron(U @ common, U.conj().T @ common)
    exchange = np.kron(U.conj().T, U) @ np.eye(25).reshape(5, 5, 25).swapaxes(
        0, 1
    ).reshape(25, 25)
    a, b = detector(i), detector(j)
    assert [a[0], b[0]] == row["release"] == [724, 1051]
    assert h[0, row["release"]].tolist() == row["sign"]
    read = np.kron(a[1], b[1])
    plus, minus = (
        (incoming + exchange @ incoming) / 2,
        (incoming - exchange @ incoming) / 2,
    )
    assert np.vdot(minus, minus).real == pytest.approx(
        (1 - row["overlap"]) / 2, abs=1e-12
    )
    assert abs(read @ plus) ** 2 + abs(read @ minus) ** 2 == pytest.approx(
        (np.prod(row["direct"]) + np.prod(row["swap"])) / 2, abs=1e-12
    )
