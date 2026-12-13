"""Which calibrated records force a mutual charge response without selecting a port?"""

import json
from pathlib import Path

import numpy as np

from . import mutual as m


def coefficients(chart):
    steps, v, *_ = m.s.twins.spectrum(chart)
    _, fields = m.d.sector(chart, m.s.twins.ZERO)
    a, b = [v.conj().T @ ((fields @ h / 4)[:, None] * v) for h in m.AXES]
    theta = -np.angle((v.conj().T @ steps[-1] @ v).diagonal()) % (2 * np.pi)
    gap = theta[None, :] - theta[:, None]
    residue = (a * b.T).real
    kernels = np.array(
        [-np.sin(gap) / (np.cos(2 * np.pi / n) - np.cos(gap)) for n in m.PERIODS]
    )
    rows = (kernels * residue).sum(2)
    histograms = np.vstack([abs(t @ v) ** 2 for t in steps[:2]])
    return theta, rows, residue, kernels, histograms


def read(mounted=False):
    raw = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    chart = m.d.wiring(mounted)
    assert raw["chart"] == chart
    theta, r, c, k, h = coefficients(chart)
    p = 1 + np.sin(theta)
    p /= p.sum()
    eye = np.eye(len(p))
    w = []
    rem = r[1] - r[0]
    shift = 0.0
    for line in raw["calibration"]["lines"]:
        i, j = line["pair"]
        diff = eye[i] - eye[j]
        w.append(diff * c[i, j])
        factor = k[1, i, j] - k[0, i, j]
        shift += factor * line["weight"]
        rem -= factor * w[-1]
        assert abs(w[-1] @ p - line["weight"]) < 1e-13
    change = shift + np.array([min(rem), max(rem)])
    assert 0.564 < change[0] < change[1] < 0.595
    # Passive prefix mixtures. Only prefixes of lengths two and six carry the low lines.
    prefixes = np.tril(np.ones((15, 15))) / np.arange(1, 16)[:, None]
    base = 2 * (p[1] - p[2]) * prefixes[1] + 6 * (p[5] - p[6]) * prefixes[5]
    answers = []
    for n in (4, 8):
        x = base + (1 - base.sum()) * prefixes[n - 1]
        assert min(x) >= 0 and max(np.diff(x)) <= 0 and abs(x.sum() - 1) < 1e-14
        assert max(abs(np.array(w) @ (x - p))) < 1e-14
        answers.append(r @ x)
    # Fix the four individual populations and two charge histograms.
    C = np.vstack([h, eye[[1, 2, 5, 6]]])
    bounds = []
    for index, sign in [(12, 1), (11, -1)]:
        A = np.vstack([C, eye[index]])
        dual = np.linalg.lstsq(A.T, r.T, rcond=None)[0]
        assert np.max(abs(A.T @ dual - r.T)) < 1e-8
        assert min(sign * dual[-1]) > 40 and max(abs(dual).sum(0)) < 4000
        bound = dual[:-1].T @ (C @ p)
        # Exhibit the two endpoints as well as the separating inequalities.
        x = np.linalg.lstsq(A, np.r_[C @ p, 0], rcond=None)[0]
        assert min(x) > -1e-10 and max(abs(C @ (x - p))) < 1e-11
        assert max(abs(r @ x - bound)) < 1e-8
        bounds.append(bound)
    assert bounds[1][0] < -0.31 and bounds[0][1] > 0.071
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        periods=list(m.PERIODS),
        stationary_change=change.round(7).tolist(),
        passive_controls=np.round(answers, 7).tolist(),
        joint_lower=bounds[0].round(7).tolist(),
        joint_upper=bounds[1].round(7).tolist(),
    )


if __name__ == "__main__":
    m.d.m.cli(read, __file__)
