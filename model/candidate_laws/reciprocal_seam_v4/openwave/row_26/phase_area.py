"""Combine a phase ruler and a two-way echo without assuming equal clocks."""

from functools import cache
import json
from pathlib import Path

from flint import arb, arb_mat, ctx
import numpy as np

from . import radar_clock as radar
from ..row_27 import phase_flight

OUT = Path(__file__).with_suffix(".json")
FIT = {5: [0, 1, 2, 3, 4], 4: [0, 1, 3, 4]}


def guide():
    return json.loads(phase_flight.OUT.read_bytes())


@cache
def values():
    return np.array(
        [
            [entry[k] for entry in guide()["bands"]]
            for k in ("k", "omega", "speed", "S", "near_phase")
        ]
    )


def columns(k, w, v):
    return np.array(
        [k, -w / v, -1 / v, -1 / (v * np.sin(w)), -(1 - np.cos(k)) / (v * np.sin(w))]
    ).T


def system(n, a):
    if n == 5:
        return a
    if n == 4:
        return np.column_stack((a[:, 0] + a[:, 1], a[:, 2:]))
    raise ValueError("four or five pitches")


def verify(n):
    """Certified bounds for nominal pitches, including the offset of the optical input."""
    with ctx.workprec(150):
        rows = []
        for x in values()[0]:
            k = arb(str(x))
            w = ((1 + k.cos()) / 2).acos()
            v = k.sin() / (2 * w.sin())
            rows.append(
                [k, -w / v, -1 / v, -1 / (v * w.sin()), -(1 - k.cos()) / (v * w.sin())]
            )
        a = rows if n == 5 else [[x + y, *rest] for x, y, *rest in rows]
        base = arb_mat([a[i] for i in FIT[n]])
        inv = base.inv()
        weights = inv.tolist()[0]
        gain = sum(map(abs, weights))
        assert gain < (5.06 if n == 5 else 1.46)
        extra = (
            0 if n == 5 else sum(weights[j] * rows[i][1] for j, i in enumerate(FIT[n]))
        )
        held = (arb_mat([a[5]]) * inv).tolist()[0]
        return dict(
            determinant=float(base.det()),
            weights=list(map(float, weights)),
            half_phase_gain=float(gain),
            optical_weight=float(extra),
            held_gain=float(sum(map(abs, held))),
        )


def decode(half, optical=None):
    k, w, v, *_ = values()
    a = columns(k, w, v)
    n = 5 if optical is None else 4
    rhs = half if n == 5 else half + a[:, 1] * optical
    mat = system(n, a)
    x = np.linalg.solve(mat[FIT[n]], rhs[FIT[n]])
    return dict(
        length=float(x[0]), parameters=x.tolist(), held=float((rhs - mat @ x)[-1])
    )


def ray(t, record, path, *, rescale=False, spoiled=False, drift=0.0):
    """Supplied smooth path. Positive t keeps the local gap nonnegative."""
    k, w, *_ = values()
    k, w = k[:, None], w[:, None]
    nodes, weights = np.polynomial.legendre.leggauss(12)
    x = (1 + nodes) / 2
    g = 6 * x * (1 - x)
    a, b = path
    h = record["proper"][path] / 2
    optical = record["echo"][path] / 2 - record["clocks"][a]
    left, right = record["clocks"][a], record["clocks"][b]
    lapse = left * (1 - x) + right * x + g * (h - optical - (left + right) / 2)
    # Both selected blank chords have length one. The physical line element
    # integrates to the required first variation, with linear endpoint motion.
    ds = (1 + t * optical) * (1 + t * lapse)
    cell = (1 + t * lapse) if rescale else 1
    duration = cell * (1 + t * drift * g)
    offset = 0.003 * g
    extra = np.zeros_like(k)
    if spoiled:
        extra[-1] = 0.01
    local = (w - t * (offset + extra * g)) * duration / (1 + t * lapse)
    y = 1 - (1 - 0.0004 * t * g - np.cos(local)) / (0.5 - 0.002 * t * g)
    if np.any(abs(y) >= 1):
        raise ValueError("outside pitch band")
    return (np.arccos(y) * (ds / cell)) @ (weights / 2)


def experiment(record, *, dt=0.00003, **kw):
    echo = {p: record["echo"][p] for p in radar.slopes()}
    arms = {}
    decoders = {}
    for p in radar.CHORDS:
        field = np.array([ray(i * dt, record, p, **kw) for i in range(5)])
        shift = (np.array([-25, 48, -36, 16, -3]) @ field) / (12 * dt)
        optical = echo[p] / 2 - radar.read_clocks(echo)[p[0]]
        arms[p] = dict(half_slopes=shift.tolist(), optical=optical)
        for name, reference in (("five", None), ("four", optical)):
            result = decode(shift, reference)
            arms[p][name] = result
            decoders.setdefault(name, {})[p] = 2 * result["length"]
    return dict(
        inputs=arms,
        physical=record["area"],
        inferred={k: radar.curvature(echo, h)["area"] for k, h in decoders.items()},
    )


def area_contrast(echo, slopes, n):
    """Propagate raw directed echo and half-phase slope errors to area."""
    rates = radar.read_clocks(echo)
    h = {}
    for p in radar.CHORDS:
        optical = echo[p] / 2 - rates[p[0]]
        h[p] = 2 * decode(slopes[p], None if n == 5 else optical)["length"]
    return radar.curvature(echo, h)["area"]


def gains(n):
    a = {p: 0.0 for p in radar.slopes()}
    b = {p: np.zeros(6) for p in radar.CHORDS}
    echoes = {}
    phases = {}
    for k in a:
        a[k] = 1.0
        echoes[k] = area_contrast(a, b, n)
        a[k] = 0.0
    for k in b:
        row = []
        for i in FIT[n]:
            b[k][i] = 1.0
            row.append(area_contrast(a, b, n))
            b[k][i] = 0.0
        phases[k] = row
    return dict(
        echo=echoes,
        half_phase=phases,
        echo_gain=sum(map(abs, echoes.values())),
        half_phase_gain=float(abs(np.array(list(phases.values()))).sum()),
    )


def report():
    records = radar.cases()
    k, w, v, far, near = values()
    native = {}
    for name, s in (("far", far), ("near", near)):
        native[name] = decode(s / 2)
    return dict(
        guide_manifest=guide()["manifest"],
        survey_manifest=json.loads(radar.OUT.read_bytes())["manifest"],
        k=k.tolist(),
        omega=w.tolist(),
        speed=v.tolist(),
        native=native,
        nominal={str(n): verify(n) for n in FIT},
        gains={str(n): gains(n) for n in FIT},
        controls={name: experiment(r) for name, r in records.items()},
        rescaled=experiment(records["hidden"], rescale=True),
        drift=experiment(records["de_sitter"], drift=0.02),
        spoiled=experiment(records["de_sitter"], spoiled=True),
        survey_measurement=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
