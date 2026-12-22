"""Three fixed projected questions on each actual dipole measurement."""

import json
import numpy as np
from scipy.special import erf
from . import collect

SQ2 = np.sqrt(2)


def polar(s):
    """Mean projected direction of a translated standard three-normal."""
    s = np.asarray(s, dtype=float)
    f = np.empty_like(s)
    tiny = s < 1e-2
    a = s[tiny]
    f[tiny] = np.sqrt(2 / np.pi) * a * (2 / 3 - a * a / 15 + a**4 / 140)
    b = s[~tiny]
    f[~tiny] = (1 - 1 / b**2) * erf(b / SQ2) + np.sqrt(2 / np.pi) * np.exp(
        -b * b / 2
    ) / b
    return f


def questions(x, y, z):
    radius = np.linalg.norm(x, axis=1)
    n = x / np.where(radius > 0, radius, 1)[:, None]
    v = x[0] - (n @ x[0])[:, None] * n
    axis = np.linalg.norm(v, axis=1)
    good = (radius > 1e-6) & (radius[0] > 1e-6) & (axis > radius[0] * 1e-6)
    u = n[good]
    a = v[good] / axis[good, None] * np.sqrt(3)
    dirs = np.stack([u, (u + a) / 2, (u - a) / 2], axis=1)
    np.testing.assert_allclose(np.linalg.norm(dirs, axis=2), 1, atol=1e-9, rtol=0)
    values = (dirs * y[good, None, :]).sum(2) / np.linalg.norm(y[good], axis=1)[:, None]
    margins = values - erf(z[good, None] / SQ2)
    guard = min(np.min(abs(values)), np.min(abs(margins)))
    if not guard > 1e-8:
        raise ValueError("unresolved sign")
    return good, np.sign(values).astype(int), np.sign(margins).astype(int), float(guard)


def answer(seq, mean):
    if not np.all(abs(seq) == 1):
        raise ValueError("not binary")
    forecast = float((1 + mean).sum() / 2)
    return dict(
        positive=int((seq > 0).sum()),
        expected=round(forecast, 5),
        residual=round(float(np.sum(seq - mean) / np.sqrt(np.sum(1 - mean**2))), 5),
    )


def score(seq, stake):
    if not (abs(stake) < 1).all():
        raise ValueError("invalid test factors")
    return round(float(np.log1p(stake * seq).sum()), 6)


def contrast(y):
    return y[:, 1] + y[:, 2] - y[:, 0]


def group(radius, labels, ref):
    cut = np.isin(labels, ref["labels"])
    if int(cut.sum()) != ref["n"]:
        raise ValueError("different electrical group")
    values = radius[cut]
    return dict(
        n=len(values),
        mean=round(float(values.mean()), 6),
        mean_square=round(float((values**2).mean()), 6),
    )


def encoded(y):
    return "".join(str(k) for k in ((y > 0) @ [4, 2, 1]))


def assess(x, y, z, ref):
    good, raw, threshold, margin = questions(x, y, z)
    s = np.linalg.norm(x, axis=1) / np.sqrt(3)
    f = polar(s)
    r = s[good]
    # The raw linear contrast, under the calibrated Gaussian instrument.
    bias = 2 * erf(r / (2 * SQ2)) - erf(r / SQ2)
    a = contrast(raw)
    b = contrast(threshold)
    labels = np.arange(ref["first"], ref["last"] + 1)
    return dict(
        readings=len(s),
        eligible=len(a),
        excluded=labels[~good].tolist(),
        min_margin=round(margin, 9),
        raw=dict(
            contrast=answer(a, bias),
            normal=answer(raw[:, 0], erf(r / SQ2)),
            linear_log=score(a, bias),
            bits=encoded(raw),
        ),
        threshold=dict(
            contrast={str(k): int((b == k).sum()) for k in (-3, -1, 1, 3)},
            normal=answer(threshold[:, 0], f[good]),
            linear_log=score(b, bias / 3),
            blank_log=score(threshold[:, 0], f[good]),
            bits=encoded(threshold),
        ),
        low=group(f, labels, ref["low"]),
        high=group(f, labels, ref["high"]),
    )


def report():
    return dict(
        input=collect.archive.digest(collect.VIEW / "hashes.json"),
        decision="log(900)",
        starts={k: assess(*vals) for k, *vals in collect.inputs()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
