"""Read delivered records only. No closing report enters either detector."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.fft import dst
from scipy.stats import chi2, norm

from ...chime import sphere
from ...unison_loom import relativity as kg
from ...unison_spindle.regular_ball import drive, independent, optics
from ...unison_spindle.wall_balance import power

OUT = Path(__file__).with_name("bounds.json")
MANIFEST = "d98f9f641a3edb31a84e1ee5315ad653f20b54c4e540db47fe5765bb235d4af5"
TAIL = 0.01 / (16 * 16)
FOLLOWUP_TAIL = 0.01 / (16 * 2)
VAR = 3.0


def current(info, lab, edges):
    """Resolve both ends using the posted order of this write."""
    t, n, k = lab.shape
    if (t, n, k) != (info["passes"], len(info["faces"]), 3):
        raise ValueError("wrong contact list shape")
    baseline = np.asarray(info["partners"])
    if not np.all(np.sort(lab, axis=2) == np.sort(baseline, axis=1)):
        raise ValueError("wrong peers")
    words = sphere._codes(info).reshape(n, t, 3).transpose(1, 0, 2).astype(int)
    left, right = edges.T

    def endpoint(a, b):
        slots = (lab[:, a] == b[:, None]).argmax(axis=2)
        return words[np.arange(t)[:, None], a, slots]

    code = endpoint(left, right)
    a, b, x, y = code // 27, code // 9 % 3, code // 3 % 3, code % 3
    if np.any(a > 2) or np.any(a + b != x + y):
        raise ValueError("bad transfer")
    if np.any(endpoint(right, left) != 27 * b + 9 * a + 3 * y + x):
        raise ValueError("opposite receipts disagree")
    return x - a


def check(score, df):
    tail = min(chi2.cdf(score, df), chi2.sf(score, df))
    return dict(score=score, df=df, tail=tail, rejected=bool(tail < TAIL))


def whiten(residual, extra):
    """Diagonalize differences of independent opening errors plus fresh loop noise."""
    n = len(residual)
    j = np.arange(1, n + 1)[:, None]
    spectrum = 4 * np.sin(np.pi * j / (2 * (n + 1))) ** 2
    z = dst(residual, type=1, axis=0, norm="ortho")
    return z / np.sqrt(VAR * (spectrum + extra))


def changes(residual, extra):
    return check(np.sum(whiten(residual, extra) ** 2), residual.size)


def multiplier(observed, transfers, extra):
    """Follow-up on the same records. One coefficient on the full signed current."""
    y = whiten(observed, extra)
    x = whiten(transfers, extra)
    precision = np.sum(x * x)
    if not precision:
        return None
    estimate = np.sum(x * y) / precision
    margin = norm.isf(FOLLOWUP_TAIL) / np.sqrt(precision)
    return dict(estimate=estimate, interval=[estimate - margin, estimate + margin])


def band_limits(y, prediction):
    n = len(y)
    score = np.sum(y**2) / VAR
    low, high = power.limits(score, y.size, TAIL)
    if high is None:
        raise ArithmeticError("opening power below instrument range")
    length = np.linalg.norm(prediction)
    signed = np.sum(y * prediction) / length if length else 0.0
    gap = max(0, abs(signed) - np.sqrt(VAR) * norm.isf(TAIL))
    lower = max(low * VAR, gap**2) / n
    if lower > high * VAR / n:
        raise ArithmeticError("inconsistent power limits")
    return dict(
        score=score,
        power_interval=[low * VAR / n, high * VAR / n],
        projection=signed,
        directional_floor=gap**2 / n,
        lower=lower,
    )


def read(info, tape):
    """A single receiver, after final delivery. The cut at T lacks a next opening."""
    t = info["passes"]
    if t < 2:
        return dict(cuts=0)
    chart = {k: info[k] for k in ("faces", "level", "neighbors", "partners")}
    mesh = kg.layout(chart)
    inst = kg.instrument(chart)
    P = inst["P"][:, :8]
    np.testing.assert_allclose(P.T @ P, np.eye(8), atol=1e-11)
    J = current(info, tape["lab"], mesh.pair)[:-1] @ P
    h_k = kg.H * inst["k"][:8]
    rate = tape["rate"][:-1]
    loops = (2 * rate[:, :, 1] - 3 * rate[:, :, 3]) / 5
    force = ((loops * inst["sgn"]) @ inst["V"][:, :8]) * h_k
    extra = inst["alpha"][:8] * h_k**2
    raw = (tape["lo"] + tape["hi"]) / 2
    opening = raw @ P
    delta = np.diff(opening, axis=0)
    checks = dict(
        blank=check(np.sum(opening[0] ** 2) / VAR, 8),
        both=changes(delta - J + force, extra),
        no_current=changes(delta + force, extra),
        no_loop=changes(delta - J, 0.0),
    )
    prediction = np.cumsum(J - force, axis=0)
    alt = raw[1:] @ independent.layout(chart)[0]
    bands = []
    for degree in (1, 2):
        s = kg.band(degree)
        result = band_limits(opening[1:, s], prediction[:, s])
        alt_score = np.sum(alt[:, s] ** 2) / VAR
        result["basis_error"] = abs(result["score"] - alt_score) / (1 + result["score"])
        if result["basis_error"] > 1e-9:
            raise ArithmeticError("basis dependent")
        bands.append(result)
    cal = drive.scales(inst)
    coefficients = optics.factors(cal)

    def bound(field):
        return sum(
            b["lower"] * c[field] for b, c in zip(bands, coefficients, strict=True)
        )

    mass = bound("mass_per_power")
    free = bound("free_per_power")
    return dict(
        cuts=t - 1,
        checks=checks,
        followup_current=multiplier(delta + force, J, extra),
        bands=bands,
        calibration=dict(speed=cal[0], beta=cal[1], coefficients=coefficients),
        mass_floor=mass,
        curvature_drop=4 * mass,
        hawking=mass / (8 * np.pi),
        free_floor=free,
        corrected_drop=4 * free,
        boundary_threshold=3 * free,
    )


def run():
    from ..records import ROOT, cases

    if sha256((ROOT / "manifest.json").read_bytes()).hexdigest() != MANIFEST:
        raise ValueError("changed manifest")

    names = {
        f"{policy}/L2-{seed}/quiet"
        for policy in ("shuttle", "spindle")
        for seed in range(114093, 122093, 1000)
    }
    rows = {}
    calibration = None
    for key, info, tape in cases():
        if key not in names:
            continue
        if key in rows:
            raise ValueError("duplicate delivery")
        row = read(info, tape)
        if row["cuts"]:
            this = row.pop("calibration")
            if calibration is not None and calibration != this:
                raise ValueError("different angular calibrations")
            calibration = this
        rows[key] = row
    if rows.keys() != names:
        raise ValueError("incomplete quiet series")
    return dict(
        manifest_sha256=MANIFEST,
        tail=TAIL,
        followup_tail=FOLLOWUP_TAIL,
        calibration=calibration,
        cases=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(run(), indent=1, sort_keys=True, allow_nan=False) + "\n")
