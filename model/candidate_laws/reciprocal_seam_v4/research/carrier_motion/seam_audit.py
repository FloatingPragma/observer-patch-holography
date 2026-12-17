"""Open the launch key only after pinning the reconstructions.

The rectangular frequency sum independently integrates two native
electric words directly from their double primitive.
"""

import json

import numpy as np
from scipy.fft import dct
from scipy.interpolate import CubicSpline

from . import seam_paths as reader
from . import seam_pulses as q
from .outer_check import read
from .registration import HERE, digest

FIT = "2a1718d6d601b95b113efbd67df3e230586c21d551ed2b43af0654b705ec12fc"


def torus(size):
    raw = q.filters()[:, 1]
    # Independently build the integrated chronological weights.
    w = -np.cumsum(np.cumsum(raw[:0:-1]))[::-1]
    c = (
        dct(w, type=1, n=q.N * 128 + 1)
        * 4
        * np.sin(np.linspace(0, np.pi / 2, q.N * 128 + 1)) ** 2
    )
    curve = CubicSpline(np.linspace(0, np.pi, len(c)), c)
    v = np.arange(size) * 2 * np.pi / size
    out = []
    for cut in v.reshape(-1, 64):
        x = cut[:, None]
        m = 4 * (np.sin(x / 2) ** 2 + np.sin(v / 2) ** 2 + np.sin((x - v) / 2) ** 2)
        omega = np.sqrt(m * (1 - m / 36))
        theta = 2 * np.arcsin(np.sqrt(m) / 6)
        value = curve(theta) ** 2 / np.where(omega == 0, 1, omega)
        out.append(
            [value.sum(), (value * np.cos(x * 20) * np.exp(-1j * theta * 128)).sum()]
        )
    return 2 * np.pi * 128 / np.sqrt(3) / size**2 * np.sum(out, axis=0)


def compare():
    prev = None
    values = []
    for n in (1024, 2048, 4096):
        z = torus(n)
        target = [q.quadrature(2)[3][1], q.matrix((20, 0), 2)[-1, 1]]
        err = abs(z - target)
        if prev is not None:
            assert (err * 15 < prev).all()
        prev = err
        values.append((err * 10**9).round().astype(int).tolist())
    assert prev.max() < 8e-6
    return values


def audit_law(data):
    # This side never uses recovered radii or contact positions.
    packet = np.array([w for xy, w in q.PARAMS])
    xy = (
        np.array([xy for xy, w in q.PARAMS])
        @ np.array([[1, 0], [0.5, np.sqrt(0.75)]])
        * np.sqrt(6)
        / q.RATE
    )
    t = np.array(q.LAGS) / q.RATE
    vf = packet / (1 + abs(packet) ** 2)
    z = vf.real[:, None] + t * vf.imag[:, None]
    path = np.concatenate(
        [np.broadcast_to(xy[:, None, :], (*z.shape, 2)), z[..., None]], axis=2
    )
    s = np.sum(xy**2, axis=1)[:, None] + (1 + 1j * t) ** 2 + 0.25

    def expected(w):
        return (1 / s + w[:, None] / s**2) / np.sqrt(1 + 2 * abs(w[:, None]) ** 2)

    oracle = expected(packet)
    alt = expected(-packet)
    score = {}
    for lab, d in data["homes"].items():
        _, pos, speed, bias, _pred, got = reader.report(d, data["digits"], lab)
        normal = np.linalg.norm(path - pos, axis=-1)

        def discrepancy(x, got=got):
            return np.max(np.abs(got[:, 1:] - x[:, 1:]), axis=1)

        assert discrepancy(oracle).max() < 0.067
        assert ((discrepancy(alt) > 0.1) == (packet != 0)).all()
        assert normal.max() < 0.017
        # Recover the rank of the centres of the alternative preparations
        # from the first comparison. Each location occurs at several depths.
        sv = np.linalg.svd(pos[:, 0] - pos[:, 0].mean(axis=0), compute_uv=False)
        score[lab] = {
            "maximum_planar_error": np.linalg.norm(xy - pos[:, 0, :2], axis=1).max(),
            "maximum_centre_error": normal.max(),
            "maximum_speed_parameter_error": abs(speed - vf.imag).max(),
            "maximum_complex_bias_error": abs(bias - packet).max(),
            "later_answer_error": discrepancy(oracle).max(),
            "later_reversed_above_tenth": int((discrepancy(alt) > 0.1).sum()),
            "minimum_wrong_side_miss": discrepancy(alt)[packet != 0].min(),
            "centred_singular_values": sv.tolist(),
        }
    return score


def make():
    assert FIT == digest(HERE / "seam_paths.json")
    raw = read("seam_pulses")
    assert read("seam_paths")["input"] == digest(HERE / "seam_pulses.json")
    check = audit_law(raw)
    rough = q.generate(1)
    gap = max(
        abs(np.asarray(rough[h]["cases"]) - np.asarray(d["cases"])).max()
        for h, d in raw["homes"].items()
    )
    assert gap <= 1
    return {
        "forecast": FIT,
        "comparison": check,
        "torus_errors_billionths": compare(),
        "quadrature_refinement_max_digits": int(gap),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
