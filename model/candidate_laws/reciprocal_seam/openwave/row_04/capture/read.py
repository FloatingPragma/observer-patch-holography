"""Integer witness from the six preparations, signs and sharp-address responses."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
UNIT = 10**12
EPS = Fraction(1, 10**6)
AXES = np.array([np.eye(2), [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], np.diag([1, -1])])
PAULI = np.stack([np.kron(a, np.kron(b, c)) for a, b, c in product(AXES, repeat=3)])
ANCHOR = "43/4/2"


def recover(bank):
    r = np.array(bank, dtype=np.int64)
    if r.shape != (6, 18) or np.max(abs(r[:, 0] + r[:, 16:].sum(axis=1) - UNIT)) > 2:
        raise ValueError("lost trial")
    if np.any(abs(r[:, :16]) > r[:, :1]) or np.any(r[:, 16:] < 0):
        raise ValueError("bad sign or flag")
    a, b = r[::2, :16], r[1::2, :16]
    if np.max(abs((a + b) - (a + b)[2])) > 2:
        raise ValueError("inconsistent input ensembles")
    return np.vstack([(a + b)[2], a - b]).reshape(-1)


def select(bank, direction=None):
    M = np.einsum("i,ijk->jk", recover(bank), PAULI) / (16 * UNIT)
    values, v = np.linalg.eigh(M)
    if direction is not None:
        # Simultaneous openings have a numerical null pair. LAPACK can rotate
        # its eigenvectors. Check the saved detector against the whole pair.
        assert max(abs(values[:2])) < 1e-12 and 1e-8 < values[2]
        assert np.shape(direction) == (8, 2)
        assert all(type(a) is int for row in direction for a in row)
        x = np.array([complex(a, b) for a, b in direction]) / 10**5
        # Sixteen real components rounded to half a division each.
        assert abs(np.linalg.norm(x) - 1) <= 2e-5
        assert np.linalg.norm(v[:, 2:].conj().T @ x) <= 2e-5
        return direction
    x = v[:, 0]
    x = x * np.exp(-1j * np.angle(x[np.argmax(abs(x))]))
    return np.rint(np.column_stack((x.real, x.imag)) * 10**5).astype(int).tolist()


def weights(direction):
    v = np.asarray(direction)
    x = v[:, 0] + 1j * v[:, 1]
    assert x.shape == (8,) and np.max(abs(x)) <= 2e5
    y = np.einsum("i,kij,j->k", x.conj(), PAULI, x)
    assert (
        not np.any(y.imag) and np.array_equal(y.real, np.rint(y.real)) and y[0].real > 0
    )
    return [int(w.real) for w in y]


def interval(bank, w):
    # Each Pauli expectation uses a sum or difference of two weighted input reports.
    d = recover(bank)
    point = Fraction(
        -sum(int(a) * b for a, b in zip(d, w, strict=True)), 16 * UNIT * w[0]
    )
    e = EPS * Fraction(sum(map(abs, w)), 8 * w[0])
    return [
        (10**9 * (point - e)).__floor__() / 1e9,
        (10**9 * (point + e)).__ceil__() / 1e9,
    ]


def assess(r):
    if (
        r["unit"] != UNIT
        or r["inputs"] != ["X+", "X-", "Y+", "Y-", "Z+", "Z-"]
        or r["columns"]
        != [a + b for a, b in product("IXYZ", repeat=2)]
        + ["failed_stay", "failed_move"]
    ):
        raise ValueError("settings")
    rows = r["records"]
    fixed = select(rows[ANCHOR])
    w = weights(fixed)
    scan = {k: interval(b, w) for k, b in rows.items() if k.endswith("/4/2")}
    simultaneous = json.loads((HERE / "simultaneous.json").read_bytes())
    assert set(simultaneous) == {k for k in rows if k.split("/")[1] == k.split("/")[2]}
    opt = {
        k: interval(b, weights(select(b, simultaneous.get(k))))
        for k, b in rows.items()
    }
    return dict(
        release=r["release"],
        manifest_sha256=r["manifest_sha256"],
        contacts=r["contacts"],
        distances=r["distances"],
        error=float(EPS),
        selected=ANCHOR,
        direction=fixed,
        weights=w,
        heralds=[row[0] / UNIT for row in rows[ANCHOR]],
        fixed=scan,
        controls={k: interval(r[k], w) for k in ["marked", "shuffled"]},
        refitted=opt,
        record_sha256=sha256((HERE / "reports.json").read_bytes()).hexdigest(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = assess(json.loads((HERE / "reports.json").read_text()))
    p = HERE / "comparison.json"
    if parser.parse_args().write:
        p.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(p.read_text()) == data
