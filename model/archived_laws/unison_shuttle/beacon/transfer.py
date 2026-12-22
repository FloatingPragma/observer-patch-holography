"""Compare the next outward electric impulse with measured loop quadratures."""

from hashlib import sha256
import json
from pathlib import Path
from statistics import NormalDist
import sys

import numpy as np

from ..cycles import paths, prices
from ..transit import surveys

HERE = Path(__file__).parent
PLAN = "daa0ccdd63b44eebb50dfe618b51d19edc4dd995c827ef80dffd74e05e625b28"
CRITICAL = NormalDist().inv_cdf(1 - 0.01 / 56)


def targets(pair, gain):
    """t = 2 through T-2. Exclude any shared home over the three labels."""
    i, j = pair.T
    moving = np.zeros((len(gain), int(pair.max()) + 1), dtype=bool)
    t, e = np.nonzero(gain)
    moving[t, i[e]] = moving[t, j[e]] = True
    near = moving[:-3] | moving[1:-2] | moving[2:-1]
    return ~(near[:, i] | near[:, j])


def weights(mask, pattern):
    labels = np.arange(2, len(mask) + 2)
    base = np.where(mask, pattern, 0.0) * (512 / (512 + labels[:, None]))
    out = base.copy()
    for r in range(1, 5):
        out[r:] += base[:-r] / (2**r)
        out[:-r] += base[r:] / (2**r)
    return np.where(mask, out, 0.0)


def statistic(x, variance):
    se = float(np.sqrt(variance))
    if not se and x:
        raise ValueError("nonzero contrast with no detector error")
    return dict(sum=float(x), se=se, z=float(x / se) if se else None)


def score(pair, B, gain, tape):
    if len(gain) < 4:
        raise ValueError("too few active labels")
    A = B.sign()
    c = (A.T @ gain.T).T
    mask = targets(pair, gain)
    pattern = -(B @ c[1:-2].T).T
    w = weights(mask, pattern)
    norm = float(np.sum(w * pattern))
    count = int(np.count_nonzero(mask & (abs(pattern) > 1e-12)))
    del pattern
    # A given opening mean is shared by two successive increments.
    variance_y = 3 * float(np.sum(np.diff(w, axis=0, prepend=0.0, append=0.0) ** 2))
    y = (tape["lo"] + tape["hi"]) / 2
    h = np.diff(y, axis=0) - gain[:-1]
    electric = float(np.sum(w * h[2:]))
    same = float(np.sum(w * h[1:-1]))
    del y, h
    b = (B.T @ w.T).T
    t, v = np.nonzero(b)
    bv = b[t, v]
    variance_x = 39 / 25 * float(bv @ bv)
    variance = variance_x + variance_y
    # Index t=0 in the contrast refers to source label 2.
    raw = tape["rate"]
    prior = raw[t + 1, v]
    next_reading = raw[t + 2, v]
    x = next_reading[:, ::2] + 1j * next_reading[:, 1::2]
    z = x * bv[:, None] * np.array([0.4, -0.6])
    curr = c[t + 1, v]
    tests = dict(
        same=statistic(
            same + np.sum(bv * (0.4 * prior[:, 1] - 0.6 * prior[:, 3])), variance
        )
    )
    for name, turn in (
        ("actual", 0 * curr),
        ("absent", -curr),
        ("reverse", -2 * curr),
        ("early", c[t + 2, v] - curr),
        ("late", c[t, v] - curr),
    ):
        rotation = np.exp(1j * turn[:, None] * np.array([1 / 9, -1 / 6]))
        tests[name] = statistic(electric + np.sum((z * rotation).imag), variance)
        if name == "absent":
            diff = rotation - 1
            coeff = bv[:, None] * np.array([0.4, -0.6]) * diff
            tests["effect"] = statistic(
                np.sum((z * diff).imag), 3 * np.sum(abs(coeff) ** 2)
            )
    return dict(
        writes=len(gain),
        targets=count,
        mask=sha256(mask.tobytes()).hexdigest(),
        weight=norm,
        electric=electric,
        var_electric=variance_y,
        var_loop=variance_x,
        tests=tests,
    )


def measure(info, tape):
    if "seed" in info:
        raise ValueError("sealed survey required")
    mesh, _, _, entering, _, outgoing = paths.arrangements(info, tape["lab"])
    return score(mesh.pair, prices.kick_matrix(mesh), outgoing - entering, tape)


def run(*roots):
    if sha256((HERE / "TRANSFER_PLAN.md").read_bytes()).hexdigest() != PLAN:
        raise ValueError("transfer comparison changed")
    results = {}
    for root, (key, pin) in zip(roots, surveys.ARCHIVES, strict=True):
        info, tape, digest = surveys.open_survey(root, 0)
        if digest != sha256((pin / "manifest.json").read_bytes()).hexdigest():
            raise ValueError("unexpected archive order")
        seed = key.split("-")[1].split("/")[0]
        results[seed] = dict(manifest=digest, **measure(info, tape))
        del info, tape
    return dict(plan=PLAN, critical=CRITICAL, histories=results)


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=2, allow_nan=False))
