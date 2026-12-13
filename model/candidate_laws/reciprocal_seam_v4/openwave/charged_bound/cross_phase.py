"""Use two-stock readings on Level 1 to forecast a sharp quartet return on the guide."""

import argparse
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import return_mask as m

b = m.b
HERE = Path(__file__).parent
SOURCE = HERE.parent / "rest_reference/contact_phase.json"
EPS = 1e-5
H = 1e-6
ERROR = EPS * np.array([1.01, 8.04, 4.02])


def infer(doc, key):
    angles = []
    for name in ("upper", "lower"):
        rows = [r for r in doc[name][key]["readings"] if r["sign"] == [18, 28]]
        assert len(rows) == 2 and {r["arm"] for r in rows} == {"0110", "1001"}
        a, d = [np.conjugate(complex(*r["means"])) for r in rows]
        assert min(abs(a), abs(d)) > 0.706
        angles.append(np.angle(-a * d))
        if name == "upper":
            p = rows[0]["hop"]
            assert abs(p - 0.5) < 0.001
            g = np.arcsin(np.sqrt(p))
        else:
            # A charged transfer, or equivalently its two squared quadratures.
            assert abs(a) ** 2 > 0.49
    upper, lower = angles
    assert abs(upper - lower) < 0.1
    return np.array([g, upper - lower, upper])


@lru_cache(None)
def turn(g, d):
    h = g * np.array([[1, -1], [-1, 1]]) + np.diag([0, d])
    return np.diag([1, np.exp(1j * d)]) @ expm(-1j * h)


def instrument(layers):
    space = b.Space(*b.cone(1023, 1028, layers * 4))
    plans = b.layers_for(space, layers)
    flags = 2 * (space.x[0] < 1023) + (space.x[3] > 1028)
    assert b.cone(1023, 1028, layers) == (1022, 1029)
    start = b.indices(m.SOURCE - space.lo)
    assert (space.lo, space.hi) == (1018, 1034) and space.cost.max() == 131

    def amplitudes(parameters):
        g, s, w = parameters
        electric = space.cost * s / 9
        phase = np.exp(-1j * electric)
        pairs = np.exp(-1j * (2 * g + w))
        gates = []
        for plan in plans:
            moving = []
            positive = []
            for i, j, _ in plan:
                if not len(i):
                    continue
                if np.ndim(j):
                    delta = electric[j[0]] - electric[i[0]]
                    u = np.stack([turn(g, d) for d in delta], axis=2)[:, :, :, None]
                else:
                    u = turn(g, electric[i[0], j + 1] - electric[i[0], j])
                    positive.extend((i, k) for k in set(b.R) - {j, j + 1})
                moving.append((i, j, u))
            gates.append((moving, positive))
        v = np.zeros((space.size, 4, 4), complex)
        v[start, m.NEGATIVE, 0] = 1
        for t in range(1, 29):
            moving, positive = gates[(t - 1) % 7]
            b.step(v, moving, phase, 1)
            for i, k in positive:
                v[i, k] *= pairs
            if t == 7:
                for k in (3, 2, 1):
                    v[flags == k, :, k] = v[flags == k, :, 0]
                v[flags != 0, :, 0] = 0
            if t == 14:
                unmarked = v[start, m.NEGATIVE].sum()
        return np.array([unmarked, *v[start, m.NEGATIVE]])

    return amplitudes


def budget(amplitudes, params):
    a = amplitudes(params)
    differences = np.array(
        [
            (amplitudes(params + d) - amplitudes(params - d)) / (2 * H)
            for d in H * np.eye(3)
        ]
    )
    norm = np.array([8, 15, 1])[:, None] * np.array([14, 28, 28, 28, 28])
    slopes = abs(differences) + H**2 * norm**3 / 6
    radii = ERROR @ slopes + (ERROR @ norm) ** 2 / 2 + 1e-8
    e, f, h = radii[[0, 1, 4]]
    p_radius = 2 * abs(a[0]) * e + e**2
    f_radius = abs(a[1]) * h + abs(a[4]) * f + f * h
    dw = differences[2]
    dp = 2 * np.real(np.conj(a[0]) * dw[0])
    dF = np.conj(dw[1]) * a[4] + np.conj(a[1]) * dw[4]
    record = m.settings(a[1:])
    return dict(
        parameters=params.tolist(),
        p14=float(abs(a[0]) ** 2),
        F28=record["coefficient"],
        five28=record["five"],
        slope_bounds=slopes[:, [0, 1, 4]].tolist(),
        amplitude_errors=radii[[0, 1, 4]].tolist(),
        p14_error=float(p_radius),
        d_p14_dw=float(dp),
        d_F28_dw=[float(dF.real), float(dF.imag)],
        F28_error=float(f_radius),
    )


def run():
    raw = SOURCE.read_bytes()
    source = json.loads(raw)
    data, _, layers, _ = b.setup()
    fn = instrument(layers)
    signals = {
        key: budget(fn, infer(source, key))
        for key in ("registered", "additive_contact")
    }
    first, other = signals.values()
    reference = json.loads((HERE / "return_mask.json").read_bytes())["registered"][
        "reports"
    ]
    assert abs(reference["14"]["no_mask"] - first["p14"]) < 1e-13
    np.testing.assert_allclose(
        reference["28"]["five"], first["five28"], rtol=0, atol=1e-13
    )
    for field in ("p14", "F28"):
        gap = np.linalg.norm(np.array(first[field]) - np.array(other[field]))
        assert gap > first[field + "_error"] + other[field + "_error"] + 2 * EPS
    return dict(
        level1_manifest=source["manifest_sha256"],
        contact_source=sha256(raw).hexdigest(),
        level202_manifest=data["manifest_sha256"],
        guide_sha256=b.GUIDE_SHA,
        epsilon=EPS,
        parameter_errors=ERROR.tolist(),
        signals=signals,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("checks required")
    result = run()
    path = Path(__file__).with_suffix(".json")
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    b.check(result, json.loads(path.read_bytes()))
    print("Verified", path)
