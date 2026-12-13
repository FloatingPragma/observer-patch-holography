"""Check the turns with one explicit oscillator and a moving sharp charge register."""

from fractions import Fraction as F
import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport import (
    measure as m,
)

R = json.loads(m.OUT.read_text())


def test_replay():
    assert m.run() == R
    for name, t in R["measurements"].items():
        if name in ("minimum", "returned", "spoke"):
            assert t["final"] == dict(
                links=list(map(str, m.star(0))), B="0", lower=m.SITES[0]
            )
            assert not any(w["screened"] for w in t["waits"])
        if not t["waits"]:
            w = -t["transported_thirds"]
            assert list(map(F, t["final"]["links"])) == [
                x + w * k for x, k in zip(m.star(0), m.FACE, strict=True)
            ]
            assert F(t["excess_at_end"]) == F(w * w, 6)
    assert R["measurements"]["minimum"]["peak"] == "7/36"


def oscillator(n):
    # Construct the two shear unitaries directly instead of using the path phase.
    a = np.diag(np.sqrt(np.arange(1, n)), 1)
    s = 1 / np.sqrt(6)
    y = np.sqrt(9 * s) * (a + a.T)
    p = -1j * np.sqrt(9 / s) * (a - a.T)

    def expm(v):
        e, b = np.linalg.eigh(v)
        return (b * np.exp(-1j * e)) @ b.conj().T

    electric = 3 * y @ y
    magnetic = p @ p / 2
    step = expm(magnetic / 54) @ expm(electric / 54)
    ground = np.linalg.eigh(electric + magnetic - (p @ y + y @ p) / 2)[1][:, 0]
    kick = {j: expm(p * j / 108) for j in (-18, 18, 0, -4, -3, -1, 1, 3, 4)}

    def compare(program, source, screen=0, load=0):
        u = step @ kick[6 * source] @ ground
        idle = u.copy()
        q = np.array([m.Q[t] for t in m.STOCKS])
        D = np.array(
            [[int(x == i) - int(y == i) for x, y in m.EDGES] for i in range(12)]
        )
        lift = np.linalg.pinv(D)
        for j in program:
            if j >= 0:
                x, z = m.EDGES[j]
                if j < 6:
                    u = kick[q[z] - q[x]] @ u
                q[x], q[z] = q[z], q[x]
            else:
                base = lift @ q
                lower = int(np.where(q == -3)[0][0])
                full = lower < 6 and np.array_equal(q, D @ (-D[lower]))
                w = base @ base / 36 + screen * full + load * np.count_nonzero(q == -3)
                u = step @ u * np.exp(-1j * w / 3)
                idle = step @ idle * np.exp(-1j * (1 / 12 + screen + load) / 3)
        return np.vdot(idle, u)

    return compare


def test_direct_unitary():
    compare = oscillator(48)
    for key, row in R["measurements"].items():
        for f in row["fringes"]:
            z = compare(row["program"], f["source"])
            assert abs(z - complex(2 * f["X"] - 1, 1 - 2 * f["Y"])) < 1e-8
        if key in R["extra_price_controls"]:
            for name, params in [
                ("extra_on_screen", (1 / 12, 0)),
                ("extra_on_lower", (0, 1 / 12)),
            ]:
                trial = R["extra_price_controls"][key][name]
                z = compare(row["program"], 0, *params)
                assert abs(z - complex(2 * trial["X"] - 1, 1 - 2 * trial["Y"])) < 1e-8


def test_spoke_and_recovery():
    rows = R["extra_price_controls"]
    phases = [F(R["measurements"][k]["fringes"][1]["theta"]) for k in rows]
    assert phases == [F(-1, 108), F(-73, 324), F(-29, 108)]
    for row in rows.values():
        assert row["field_only"] == row["extra_on_lower"]
        assert row["field_only"]["Y"] - row["extra_on_screen"]["Y"] > 0.013
