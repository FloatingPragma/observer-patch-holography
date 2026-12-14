"""Independent checks of the exterior capacity comparison."""

import json

import numpy as np

from .history_check import compare
from .area_capacity import OUT, UNIT, entropy, live, read


def test_joint_and_held_rates():
    receipt = json.loads(OUT.read_bytes())
    compare(
        read(),
        receipt,
        (
            "fixed_slope",
            "updated_slope",
            "bulk_slope",
            "edge_slope",
            "joint",
            "held_match",
            "odd_given_branch",
            "bulk",
            "edge",
            "outside_given_branch",
            "accessible",
            "free_prior_capacity",
        ),
    )
    # Before the common plane average. Pull the three branch projectors
    # from the isolated Q polynomial and leave both exterior sites attached.
    (ref, uni, other), (a, b) = live.o.model(2)
    ident = np.eye(32)

    def odd(i, j):
        return (ident - live.o.swaps(2)(i, j)) / 2

    spectrum = live.o.patch.SPECTRUM
    for i, reg in enumerate(receipt["regions"]):
        x, y = odd(i, i + 1), odd(i + 1, i + 2)
        if i == 1:
            x, y = y, x
        u = ident - (1 + 1j) * x
        q = (2 * y + 3 * x + 2 * u.conj().T @ y @ u) / 7
        banks = []
        for z in spectrum:
            h = ident
            for w in spectrum:
                if z != w:
                    h = h @ (q - w * ident) / (z - w)
            banks.append(h)
        outside = odd(*[j for j in range(5) if not i <= j <= i + 2])
        for key, rho in zip(
            ("reference", "one_percent", "uniform", "same_triples"),
            (ref, 0.99 * ref + 0.01 * uni, uni, other),
            strict=True,
        ):
            row = reg["readings"][key]
            raw = np.array(row["joint"]) / UNIT
            expected = [
                [np.trace(rho @ h @ s).real for s in (ident - outside, outside)]
                for h in banks
            ]
            np.testing.assert_allclose(raw, expected, rtol=0, atol=6e-11)
            np.testing.assert_allclose(
                raw[:, 0] / 2, np.array(row["held_match"]) / UNIT, rtol=0, atol=1e-10
            )
            if key != "same_triples":
                np.testing.assert_allclose(
                    b @ a @ rho @ a.conj().T @ b.conj().T, rho, atol=1e-13, rtol=0
                )


def test_balances_and_information():
    left, center, right = json.loads(OUT.read_bytes())["regions"]
    assert left["readings"] == right["readings"]
    for reg in (left, center):
        rows = reg["readings"]
        start, end = rows["reference"], rows["uniform"]
        assert reg["bulk_slope"] + reg["edge_slope"] > 0.15 * UNIT
        assert end["bulk"] + end["edge"] - start["bulk"] - start["edge"] > 0.07 * UNIT
        assert reg["fixed_slope"] < 0 < reg["updated_slope"]
        for v in rows.values():
            a, b = np.array(v["odd_given_branch"])[[0, 1]] / UNIT
            if a == b:
                continue
            q = np.array(v["odd_given_branch"]) / UNIT
            lo, hi = min(q), max(q)
            gain = v["free_prior_capacity"] / UNIT
            # Independent grid of priors approaching the analytic envelope.
            t = np.linspace(0, 1, 10001)
            best = max(
                entropy(t * lo + (1 - t) * hi) - t * entropy(lo) - (1 - t) * entropy(hi)
            )
            assert (
                abs(gain - best) < 2e-9 and v["accessible"] <= v["free_prior_capacity"]
            )
    assert center["readings"]["same_triples"]["accessible"] == 0
    assert (
        center["readings"]["uniform"]["accessible"]
        > center["readings"]["reference"]["free_prior_capacity"]
    )


def test_common_channel_barrier():
    from fractions import Fraction as F

    eps = F("0.000100001")
    ranges = []
    for reg in json.loads(OUT.read_bytes())["regions"][:2]:
        r = reg["readings"]
        ref, uni = (
            [list(map(lambda a: F(a, UNIT), row)) for row in r[key]["joint"]]
            for key in ("reference", "uniform")
        )
        low = [(b - eps) / (a + b) for a, b in ref]
        high = [(b + eps) / (a + b) for a, b in ref]
        d = [sum(y) - sum(x) for x, y in zip(ref, uni, strict=True)]
        assert min(d[1:]) > 4 * eps
        ranges.append((low, high, d))
    (lo, hi, d), (ml, mh, e) = ranges
    z = F(".222")
    assert max(hi[1:]) < z < min(ml) and hi[0] < F(".301")
    assert mh[1] < ml[2] < mh[2] < ml[0]
    outer = sum((d[j] - 4 * eps) * (lo[0] - hi[j]) for j in (1, 2))
    mid = sum((e[j] + 4 * eps) * (mh[0] - ml[j]) for j in (1, 2))
    assert outer > F(".02778") and mid < F(".00456") and outer > 6 * mid
    assert (1 - z) / (1 - hi[0]) < F("1.12")
    curvature = sum(
        (d[j] - 4 * eps) * F(".77") * (z - hi[j]) ** 2
        - (d[j] + 4 * eps) * F("1.12") * (hi[0] - z) ** 2
        for j in (1, 2)
    )
    assert curvature > 0
