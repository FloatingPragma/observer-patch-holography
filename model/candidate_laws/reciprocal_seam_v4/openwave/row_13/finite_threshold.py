"""How many visits suffice to price a contiguous colour division?"""

from fractions import Fraction as R
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg.blas import zherk
from scipy.sparse import eye, hstack, kron

from . import singlet_cuts as cuts, whole_sweep

OUT = Path(__file__).with_suffix(".json")
LAYERS = cuts.s.LAYERS
UNIT = 10**9
ERR = R(2, 100000)
HALF = R(1570796327, UNIT)
# C and D starts. Column numbers in the gap basis, from zero.
SHORT = {
    "N": [[509, 574, 584, 654, 664], [654]],
    "P": [[484, 544, 554, 619, 629], [624]],
}


def panel(side):
    g = cuts.c.Positive(whole_sweep.guide(side))
    _, _, tail, triple = cuts.masks(g.data[0])
    identity = eye(len(tail), format="csr")
    det = kron(identity[:, triple], g.det[:, None], format="csr")
    end = kron(identity[:, tail], np.eye(5), format="csr")
    assert det.shape == (12600, 360) and end.shape == (12600, 1080)
    extra = kron(identity[:, ~(tail | triple)], g.det[:, None], format="csr")
    assert extra.shape == (12600, 1944)
    return g, hstack([det, end, extra], format="csr")


def duration(g, columns, offset):
    d = 0
    for step in range(4):
        row = LAYERS[(offset + step) % 4]
        d += columns.conj().T @ (g.generator(row) @ columns)
        if step < 3:
            columns = g.layer(row) @ columns
    d = d.toarray()
    assert abs(d - d.conj().T).max() < 1e-12
    return (d + d.conj().T) / 2


def certify(d, k):
    """Dyadic certificate for the computed matrix minus (k/64) I."""
    scale = 2**22
    n = len(d)
    target = np.array(d, order="F", copy=True)
    target[np.diag_indices(n)] -= k / 64
    f = np.linalg.cholesky(target)
    assert abs(f).max() < 5 and n <= 3384 and abs(d).max() < 27
    np.rint(f * scale, out=f)
    assert np.max((f.real**2 + f.imag**2).sum(1)) < 35 * scale**2
    target *= scale**2
    np.rint(target, out=target)
    # One triangle suffices. Add both row sums with the diagonal twice.
    residue = zherk(-1, f, beta=1, c=target, lower=1, overwrite_c=1)
    for j in range(n):
        residue[j, j + 1 :] = 0
    err = abs(residue.real) + abs(residue.imag)
    worst = int(np.max(err.sum(0) + err.sum(1))) + n
    assert worst * 200 < scale**2
    return R(k, 64) - R(1, 200) - R(1, 10000)


def control(g, cols, start):
    # Supplied split with all selected amplitudes equal and positive.
    x = np.asarray(cols.sum(axis=1)).ravel() / np.sqrt(cols.shape[1])
    assert abs(np.vdot(x, x) - 1) < 1e-12
    rows = []
    for step in range(4):
        layer = LAYERS[(start + step) % 4]
        field = g.y @ abs(x) ** 2
        odd = [np.linalg.norm(x - g.gates[k][0] @ x) ** 2 / 4 for k in layer]
        rows.append(np.rint(UNIT * np.array([field, *odd])).astype(int).tolist())
        x = g.layer(layer) @ x
    return rows


def total(rows):
    return sum((R(f, UNIT) + HALF * R(sum(p), UNIT) for f, *p in rows), R(0))


def low_launch(side, g):
    """Recover the earlier two prepared lines in the full signed inventory."""
    if side == "N":
        data, cols, _ = cuts.c.mobile.lift()
    else:
        lowest = cuts.c.basis()[-1][:2]
        data, cols = cuts.c.lift(np.column_stack([x for _, _, x in lowest]))
    assert all(np.array_equal(x, y) for x, y in zip(g.data, data, strict=True))
    return cols.reshape(-1, 2)


def fringe(g, x, start):
    """A single Y measurement on two oppositely shifted coherent durations."""

    def arm(t):
        y = x
        for j in range(start, start + 4):
            y = g.layer(LAYERS[j % 4], t) @ y
        return y

    early = arm(1 - 1 / 1024)
    late = arm(1 + 1 / 1024)
    return (1 + np.einsum("ij,ij->j", late.conj(), early).imag) / 2


def validate_fringe(g, x, j, columns, expected):
    # Fifth input is the independently heralded split on line one.
    v = columns[:, :360]
    yes = v @ (v.T @ x[:, 0])
    launches = np.column_stack([x @ cuts.s.probes(), yes / np.linalg.norm(yes)])
    hits = fringe(g, launches, j)
    observed = 512 * (2 * hits - 1)
    assert (
        np.max(abs(observed - np.asarray(expected) / UNIT))
        < 27**3 / (6 * 512**2) + 0.00037
    )
    rates = np.rint(hits * UNIT).astype(int).tolist()
    assert max(rates[:4]) < 503250000 < rates[4]
    return rates


def run():
    raw = {
        k: OUT.with_name(k + ".json").read_bytes()
        for k in ("split_mark", "paid_gap", "singlet_cuts")
    }
    marks, herald, launch = map(json.loads, raw.values())
    chart = cuts.s.wiring(False)
    for source in [marks, herald, launch]:
        assert all(source[k] == val for k, val in chart.items())
    assert (
        marks["cuts_sha256"]
        == herald["cuts_sha256"]
        == sha256(raw["singlet_cuts"]).hexdigest()
    )
    out = dict(
        **chart,
        unit=UNIT,
        split_dimension=3384,
        sources={k: sha256(v).hexdigest() for k, v in raw.items()},
    )
    error = (4 + 9 * R(11, 7)) * ERR + R(9, UNIT)
    for side, low, k in [("N", 3100, 225), ("P", 3261, 218)]:
        g, cols = panel(side)
        low_input = low_launch(side, g)
        rows = []
        for j in range(4):
            ref = marks[side][j]
            a, b, x, y = [
                total([[line[i] for line in visit] for visit in ref]) for i in range(4)
            ]
            m = (a + b) / 2
            bound = R(low, 1000) - 4 * error
            assert (
                bound > max(a, b)
                and (bound - a) * (bound - b) > (x - m) ** 2 + (y - m) ** 2
            )
            d = duration(g, cols, j)
            assert (
                certify(d, k) > R(351, 100)
                if side == "N"
                else certify(d, k) > R(340, 100)
            )
            assert certify(d[:360, :360], 322) > R(502, 100)
            del d
            selected = herald[side][j]
            assert selected["gap"][0][2] > 0.99999999
            readings = [
                [round(UNIT * r[2]) for r in visit] for visit in selected["visits"][:4]
            ]
            rows.append(
                dict(
                    low_probes=[round(UNIT * q) for q in [a, b, x, y]],
                    heralded=round(UNIT * total(readings)),
                )
            )
            prices = rows[-1]["low_probes"] + [rows[-1]["heralded"]]
            rows[-1]["fringe_hits"] = validate_fringe(g, low_input, j, cols, prices)
            low_input = g.layer(LAYERS[j]) @ low_input
        short = []
        for length in [1, 2, 3]:
            start = 2 if length == 3 else 3
            ids = SHORT[side][start - 2]
            rates = control(g, cols[:, ids], start)
            first = [
                [line[0] for line in visit] for visit in marks[side][start][:length]
            ]
            assert total(first) - total(rates[:length]) > 2 * error
            short.append(
                dict(
                    start="ABCD"[start],
                    counts=length,
                    columns=ids,
                    visits=rates[:length],
                    first_line=round(UNIT * total(first)),
                )
            )
        out[side] = dict(
            low_ceiling=low * 10**6, shift_64=k, comparisons=rows, shorter=short
        )
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
