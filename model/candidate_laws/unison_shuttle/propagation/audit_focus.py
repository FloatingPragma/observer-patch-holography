"""Recount three retrospective flux comparisons at receiver 1279 from both endpoint words."""

from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
from statistics import NormalDist
import sys

import numpy as np

from . import audit_local, held
from ..circulation import audit_l3, audit_repeat
from ...chime import sphere

HERE = Path(__file__).parent


def rosters(info, tape, gains):
    # Group by each home's three visits before looking up its incident edges.
    words = sphere._codes(info).reshape(1280, info["passes"], 3)[:, 128:-1, :]
    at_unit = ((words // 27 == 1) & (words // 3 % 3 == 1)).all(axis=2)
    by_side = {}
    for i, (a, b, c) in enumerate(info["faces"]):
        for p, q in ((a, b), (b, c), (c, a)):
            by_side.setdefault(tuple(sorted((p, q))), []).append(i)
    lo, hi = np.array([by_side[k] for k in sorted(by_side)]).T
    quiet = (at_unit[lo] & at_unit[hi]).T
    assert np.all(gains[quiet] == 0)
    plus, minus = np.empty_like(quiet), np.empty_like(quiet)
    for t, visits in enumerate(tape["lab"][128:-1]):
        # The only possible moving positive is 21 -> 12 or 12 -> 21.
        # Similarly a moving negative is 10 -> 01 or 01 -> 10.
        for own, peer, sign in ((lo, hi, 1), (hi, lo, -1)):
            found = visits[own] == peer[:, None]
            assert np.all(found.sum(1) == 1)
            w = words[own, t, found.argmax(1)].astype(int)
            assert np.all((w // 3 % 3 - w // 27) == sign * gains[t])
            for dest, a, b in ((plus, 2, 1), (minus, 1, 0)):
                changed = (w == a * 27 + b * 9 + b * 3 + a) | (
                    w == b * 27 + a * 9 + a * 3 + b
                )
                if sign == 1:
                    dest[t] = changed
                else:
                    assert np.array_equal(dest[t], changed)
    assert not ((plus & minus) | (quiet & (plus | minus))).any()
    return quiet, plus, minus


def verify(row, step, w, critical):
    # Work directly with differences. Each difference has variance six
    # and adjacent differences have covariance minus three.
    val = audit_local.dot(step, w)
    var = 6 * (audit_local.dot(w, w) - audit_local.dot(w[:-1], w[1:]))
    assert var > 0
    uses = np.zeros((len(w) + 1, w.shape[1]), dtype=bool)
    uses[:-1] |= w != 0
    uses[1:] |= w != 0
    count = int(uses.sum())
    assert row["edges"] == np.count_nonzero(w) and row["apertures"] == count
    se = sqrt(var)
    excess = max(0.0, abs(val) / se - critical)
    expected = dict(
        contrast=val,
        se=se,
        norm=var / 3,
        absolute_lower=se * excess,
        squared_flux=3 * excess**2,
        focus=2 * excess**2,
        per_aperture=2 * excess**2 / count,
    )
    for key, value in expected.items():
        np.testing.assert_allclose(value, row[key], rtol=1e-8, atol=1e-10)
    return max(abs(row[k] - v) for k, v in expected.items()), abs(val) / se


def check(info, tape, rows, critical):
    ring, impulse, f, eig, P = audit_local.geometry(info, tape)
    assert eig[62] < 2 < eig[63]
    forecast = audit_local.forecasts(
        tape["rate"], (ring @ tape["close"].T).T, (ring @ f.T).T
    )
    gains = f[128:-1]
    quiet, plus, minus = rosters(info, tape, gains)
    step = (np.diff(tape["lo"][128:], axis=0) + np.diff(tape["hi"][128:], axis=0)) / 2
    full = (impulse.T @ forecast["full"].T).T
    Q = P[:, :63]

    def weights():
        yield "all", full
        yield "quiet", np.where(quiet, full, 0)
        yield "memory", np.where(quiet, (impulse.T @ forecast["memory"].T).T, 0)
        yield "positive", np.where(plus, full + gains, 0)
        yield "negative", np.where(minus, full + gains, 0)
        yield "smooth", (forecast["full"] @ (impulse @ Q)) @ Q.T

    results = {k: verify(rows[k], step, w, critical) for k, w in weights()}
    assert results.keys() == rows.keys()
    print(
        info["passes"],
        "max |error|",
        max(e for e, z in results.values()),
        "min |contrast|/se",
        min(z for e, z in results.values()),
        flush=True,
    )


def run(first, second, third):
    result = json.loads((HERE / "focus.json").read_bytes())
    assert result["plan"] == sha256((HERE / "FOCUS_PLAN.md").read_bytes()).hexdigest()
    cutoff = NormalDist().inv_cdf(1 - 0.01 / 36)
    assert abs(result["cutoff"] - cutoff) < 1e-12
    repeat = json.loads((audit_repeat.HERE / "replicate.json").read_bytes())
    for name, root, reader in (
        ("long", first, audit_l3.delivered),
        ("short", second, lambda d: audit_repeat.inbox(d, repeat)),
        ("held", third, lambda d: held.inbox(d, 1279)),
    ):
        assert (
            result[name + "_digest"]
            == sha256((root / "manifest.json").read_bytes()).hexdigest()
        )
        check(*reader(root)[:2], result[name], cutoff)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
