"""Verify transfer contrasts on four delivered Shuttle surveys at home 1279.

Read gains at higher-address endpoints. Test inactivity directly on home
words and accumulate all noise coefficients before computing variances.
The alternatives rotate measured traces while holding transfers fixed.
"""

from hashlib import sha256
import json
from math import fsum, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import diags
from scipy.stats import norm

from ...chime import sphere
from ..transit import audit_electric, audit_phase, audit_timing, surveys

HERE = Path(__file__).parent


def mask(info, owners):
    # Read each home's three contacts, so a movement out and back still counts.
    words = sphere._codes(info).reshape(len(info["faces"]), info["passes"], 3)
    still = np.all(words // 27 == words // 3 % 3, axis=2).T
    # Active labels t=2,...,T-2 have indices 1 through T-3.
    quiet = still[:-3] & still[1:-2] & still[2:-1]
    return quiet[:, owners[:, 0]] & quiet[:, owners[:, 1]]


def weights(info, tape):
    owners, _, edge_laplacian = audit_electric.geometry(info)
    ring, gains, _, _ = audit_phase.census(info, tape)
    degree = np.diff(ring.indptr)
    assert set(degree) == {5, 6}
    kick = diags(2 / degree) @ ring
    # The unoriented calculation must agree with the two oriented factors.
    coefs = edge_laplacian / 3 + kick.T @ ring
    assert np.max(abs(coefs.data), initial=0) < 1e-14
    eligible = mask(info, owners)
    labels = np.arange(2, info["passes"] - 1)
    assert eligible.shape == (len(labels), len(owners))
    assert not gains[1:-2][eligible].any() and not gains[2:-1][eligible].any()
    original = (edge_laplacian @ gains[1:-2].T).T / 3
    original[~eligible] = 0
    stencil = diags(
        [2.0 ** -abs(j) for j in range(-4, 5)],
        range(-4, 5),
        shape=(len(labels), len(labels)),
    )
    w = stencil @ (original * (512 / (512 + labels[:, None])))
    w[~eligible] = 0
    summary = dict(
        writes=info["passes"],
        targets=int((abs(original) > 1e-12).sum()),
        mask=sha256(eligible.tobytes()).hexdigest(),
        weight=float(np.sum(w * original)),
    )
    return w, (kick @ w.T).T, (ring @ gains.T).T, summary


def compare(info, tape):
    w, loop, flow, summary = weights(info, tape)
    # In opening labels j=2,...,T−1, these weights measure H_t. Shifting
    # the labels to j=3,...,T measures H_{t+1}. All scored gains vanish.
    coefficients = np.zeros((len(w) + 1, w.shape[1]))
    coefficients[:-1] -= w
    coefficients[1:] += w
    electric = {}
    for name, sl in (("same", slice(1, -1)), ("next", slice(2, None))):
        electric[name] = (
            fsum(float(np.sum(coefficients * tape[k][sl])) for k in ("lo", "hi")) / 2
        )
    variance = 3 * float(np.sum(coefficients**2))
    loop_variance = (39 / 25) * float(np.sum(loop**2))
    del coefficients, w
    summary.update(
        electric=electric["next"], var_electric=variance, var_loop=loop_variance
    )

    # A positive gain adds c_t/9 and −c_t/6 to the two loop angles.
    # Remove that turn, reverse it, or insert a different write's turn.
    c = flow[1:-2]
    offsets = dict(
        actual=0,
        absent=-c,
        reverse=-2 * c,
        early=flow[2:-1] - c,
        late=flow[:-3] - c,
        same=0,
    )
    tests = {}

    def record(name, value, var):
        se = sqrt(var)
        tests[name] = dict(sum=value, se=se, z=value / se)

    def response(values, angle):
        total = []
        for ix, rate, weight in ((0, 1 / 9, 2 / 5), (2, -1 / 6, -3 / 5)):
            # Resolve rotated imaginary parts in the two recorded quadratures.
            projection = values[..., ix] * np.sin(rate * angle)
            projection += values[..., ix + 1] * np.cos(rate * angle)
            total.append(weight * float(np.sum(loop * projection)))
        return fsum(total)

    for name, angle in offsets.items():
        same = name == "same"
        values = tape["rate"][1:-2] if same else tape["rate"][2:-1]
        total = electric["same" if same else "next"] + response(values, angle)
        record(name, total, variance + loop_variance)

    # The two next-label contrasts share the same opening readings.
    # Squared differences of rotation vectors are 4 sin²(half-angle).
    dv = (
        12
        / 25
        * float(np.sum(loop**2 * (4 * np.sin(c / 18) ** 2 + 9 * np.sin(c / 12) ** 2)))
    )
    record("effect", tests["absent"]["sum"] - tests["actual"]["sum"], dv)
    summary["tests"] = tests
    return summary


def run(*roots):
    saved = json.loads((HERE / "transfer.json").read_bytes())
    assert saved["plan"] == sha256((HERE / "TRANSFER_PLAN.md").read_bytes()).hexdigest()
    critical = norm.isf(0.01 / 56)
    assert abs(saved["critical"] - critical) < 1e-12
    assert set(saved["histories"]) == set(audit_timing.SEEDS)
    for seed, root, (name, pin) in zip(
        audit_timing.SEEDS, roots, surveys.ARCHIVES, strict=True
    ):
        info, tape, digest = surveys.open_survey(root, 1279)
        expected = saved["histories"][seed]
        assert name == f"shuttle/L3-{seed}/quiet"
        assert (
            digest
            == expected["manifest"]
            == sha256((pin / "manifest.json").read_bytes()).hexdigest()
        )
        measured = compare(info, tape)
        del info, tape
        worst = 0.0
        for k in ("writes", "targets", "mask"):
            assert measured[k] == expected[k], (seed, k, measured[k], expected[k])
        for k in ("weight", "electric", "var_electric", "var_loop"):
            np.testing.assert_allclose(measured[k], expected[k], rtol=1e-11, atol=1e-9)
            worst = max(worst, abs(measured[k] - expected[k]))
        assert measured["tests"].keys() == expected["tests"].keys()
        for name, row in measured["tests"].items():
            reference = expected["tests"][name]
            for k, value in row.items():
                np.testing.assert_allclose(value, reference[k], rtol=1e-11, atol=1e-9)
                worst = max(worst, abs(value - reference[k]))
            assert (abs(row["z"]) > critical) == (
                abs(reference["z"]) > saved["critical"]
            )
        print(
            seed,
            "1279 matched all seven tests. Maximum absolute difference",
            worst,
            flush=True,
        )


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
