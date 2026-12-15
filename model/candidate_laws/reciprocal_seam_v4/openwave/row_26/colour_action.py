"""Which occupied contacts predict the source derivative of the CD comparison?"""

from functools import cache
from pathlib import Path
import json

import numpy as np
import sympy as s

from . import exchange_form as e

OUT = Path(__file__).with_suffix(".json")
PRICES = ("GH4", "GI5", "DG8", "GH9", "GI10", "CD11")
COLOURS = PRICES[1:-1]


def overlap(x, y, den, edge, weighted):
    """Odd projection on a single polarization. Keep every lottery branch."""
    perm = e.r.perm(edge)
    a, b = x - x[perm], y - y[perm]
    w = e.r.words()[:, [e.r.m.NAMES.index(c) for c in edge]]
    weight = (
        (w == 1).sum(1) - (w == 2).sum(1)
        if weighted
        else np.ones(len(w), dtype=np.int64)
    )

    def gram(left, right, idx):
        al = (weight[:, None, None] * left).transpose(1, 0, 2).reshape(5, -1)
        ar = right[:, :, idx].transpose(1, 0, 2).reshape(5, -1)
        return s.Matrix(al @ ar.T)

    def total(idx):
        return (
            gram(a, a, idx)
            + gram(b, b, idx)
            + s.I * (gram(a, b, idx) - gram(b, a, idx))
        )

    idx = np.arange(9)
    same, swap = total(idx), total(idx.reshape(3, 3).T.ravel())
    return tuple((v / (48 * den**2)).expand() for v in (same + swap, same - 3 * swap))


@cache
def contacts():
    x = e.f.arms().real[:, :5].astype(np.int64)
    y = np.zeros_like(x)
    den = 1
    out = {}
    for n in range(1, 12):
        for edge in e.r.m.LAYERS[n % 5]:
            assert 144 * den**2 < 2**63
            out[edge + str(n)] = tuple(
                overlap(x, y, den, edge, flag) for flag in (False, True)
            )
            x, y = e.turn(x, y, edge)
            den *= 2
    return out


def columns(forms):
    def flatten(m):
        return s.Matrix(
            [m[i, j].as_real_imag()[0] for i in range(5) for j in range(i + 1)]
            + [m[i, j].as_real_imag()[1] for i in range(5) for j in range(i)]
        )

    return s.Matrix.hstack(*(flatten(z) for z in forms))


def derive(weighted):
    rows = {
        n: v[int(weighted)][1]
        for n, v in contacts().items()
        if v[int(weighted)][1] != s.zeros(5)
    }
    assert tuple(rows) == (COLOURS + ("CD11",) if weighted else PRICES)
    w = e.PILOT
    for name, h in rows.items():
        if name == "CD11":
            continue
        restricted = (w @ h @ w.H).expand()
        c = (h.trace() - restricted.trace()) / 3
        assert not weighted or c == 0
        assert (
            h - c * s.eye(5) - w.H @ (restricted - c * s.eye(2)) @ w
        ).expand() == s.zeros(5)
    matrix = columns(rows.values())
    target = columns([e.group(12, "CD")[1]])
    assert matrix.rank() == len(rows)
    coefficients = matrix.gauss_jordan_solve(target)[0]
    assert matrix @ coefficients == target
    assert coefficients[-1] == 0
    return {k: v for k, v in zip(rows, coefficients, strict=True) if v}


def meter(a, b):
    """Odd and colour-weighted odd expectations for independent signal and reference."""

    def rate(m, weighted):
        z = np.array(m, complex)
        if weighted:
            return float(np.vdot(b, z @ a).real)
        return float((np.vdot(a, z @ a) + np.vdot(b, z @ b)).real / 2)

    return {
        name: [[rate(m, i) for m in pair] for i, pair in enumerate(data)]
        for name, data in contacts().items()
    }


def angular():
    data = json.loads(Path(__file__).with_name("angular_meter.json").read_text())
    return [
        np.array(data[k][0]) + 1j * np.array(data[k][1])
        for k in ("signal", "reference")
    ]


def markers():
    """D3 and G4 are fresh position questions in the charged marker experiment."""
    data = json.loads(
        (Path(__file__).parent.parent / "row_27/visit_clock.json").read_text()
    )
    assert data["manifest_sha256"] == e.r.m.reg.DIGEST and data["names"][:2] == [
        "D3",
        "G4",
    ]
    rows = []
    for panel in data["panels"]:
        even, odd = np.array(panel["sign_rates"])[0, :, :2]
        np.testing.assert_allclose(even, odd, atol=1e-13, rtol=0)
        d, g = even.tolist()
        rows.append(
            dict(
                tag=panel["tag"],
                j=panel["j"],
                D3=d,
                G4=g,
                odd_at_centre=1 / 3 + g / 6,
                odd_slope=0.5 + d / 2 - g,
            )
        )
    return rows


def report():
    weights = [derive(flag) for flag in (False, True)]
    a, b = angular()
    panels = {}
    for name, first, second in (
        ("parallel", a, a),
        ("angular", a, b),
        ("reverse", a, -b),
    ):
        raw = meter(first, second)
        estimates = [
            sum(float(v) * raw[n][i][1] for n, v in co.items())
            for i, co in enumerate(weights)
        ]
        slope = float(
            np.vdot(second, np.array(e.group(12, "CD")[1], complex) @ first).real
        )
        panels[name] = dict(
            odd_slopes=[raw[n][0][1] for n in PRICES],
            weighted_slopes=[raw[n][1][1] for n in COLOURS],
            estimates=estimates,
            cd_slope=slope,
        )
    return dict(
        manifest_sha256=e.r.m.reg.DIGEST,
        scope="Per initial odd frequency. Estimates use plain odds then colour-weighted odds.",
        contacts=PRICES,
        charged_marker_control=markers(),
        coefficients=[{k: str(v) for k, v in co.items()} for co in weights],
        panels=panels,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
