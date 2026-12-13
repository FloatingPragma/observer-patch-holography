"""Two successive minus records test the second moment without a new apparatus."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular

from . import whole_release as w
from ..row_15 import clock_alias


def contrast(data, mask, origin):
    # QV with Q=(2I-Z-Z†)/4, V the split inclusion.
    x = w.travel(data, mask, origin)
    x.data *= np.exp(1j * w.ANGLE)
    y = w.travel(data, mask, origin, reverse=True)
    y.data *= np.exp(1j * w.ANGLE)
    return ((2 * w.columns(data, mask) - x - y.conj()) / 4).tocsc()


def certify(v, bound):
    # Factor blockwise. Never build the full square of the effect.
    groups = [v[:, i : i + 990] for i in range(0, v.shape[1], 990)]
    assert len(groups) == 8
    rows = []
    for j, a in enumerate(groups):
        left = a.conj().T
        row = []
        for k, b in enumerate(groups[:j]):
            rem = (left @ b).toarray()
            for x, y in zip(row, rows[k][:-1], strict=True):
                rem -= x @ y.conj().T
            z = solve_triangular(rows[k][-1], rem.conj().T, lower=True).conj().T
            err = rem - z @ rows[k][-1].conj().T
            assert max(w.residual(err), w.residual(err.T)) < 1e-8
            row.append(z)
        diag = (left @ a).toarray() - bound * np.eye(a.shape[1])
        for x in row:
            diag -= x @ x.conj().T
        row.append(w.factor(diag))
        rows.append(row)


def compare(step, frame):
    x = frame.copy()
    for _ in range(2):
        prev = x.copy()
        for k in range(4):
            step(x, k)
        x = (prev - np.exp(1j * w.ANGLE) * x) / 2
    return (
        np.rint(w.p.UNIT * w.p.measure((x.conj().T @ x)[None])[0]).astype(int).tolist()
    )


def read(mounted=False):
    chart = w.p.e.m.route(12, mounted)
    source = Path(w.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(source)
    assert all(ref[k] == v for k, v in chart.items())
    assert ref["manifest"] == w.p.e.m.source(mounted)[0]["manifest_sha256"]
    assert chart["layers"] == list(map(list, w.p.LAYERS))
    data, launch = w.p.layout()
    mask = w.divisions(data[0]).any(1)
    for j in range(2):
        certify(contrast(data, mask, j), 0.0023)
    step = w.p.advance(data)
    a = w.p.prepare(data, launch)[0]
    once = w.f.polar(w.f.fourth_bank(data, a))
    high = clock_alias.delayed(step, launch)[0]
    b = w.f.filter_frame(data, a)
    c = w.f.fourth_frame(data, b)
    return dict(
        **chart,
        manifest=ref["manifest"],
        source_sha256=sha256(source).hexdigest(),
        unit=w.p.UNIT,
        phase=w.ANGLE,
        split_floor=0.0022,
        unfiltered=compare(step, a),
        once=compare(step, once),
        high=compare(step, high),
        filtered=compare(step, b),
        fourth=compare(step, c),
    )


verify = w.replay("unfiltered", "once", "high", "filtered", "fourth")

if __name__ == "__main__":
    w.p.e.cli(read, __file__, verify=verify)
