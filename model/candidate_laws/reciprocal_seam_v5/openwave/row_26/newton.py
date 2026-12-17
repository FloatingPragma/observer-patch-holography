"""Fork 204. Check the static spherical reading against the three survey records."""

import json
from hashlib import sha256
from math import pi
from pathlib import Path

import numpy as np
from flint import arb, ctx

from ...research.holography.common.settled.sky import sky

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "research/holography/common/settled/sky/balls.json"
PIN = "ada74d97bcfbcc1199621da79892b02134cb6de6370c4917cf2531af36d08c55"


def contrast(rows):
    """The first and last transfers fix every affine prediction for the middle."""
    (q0, m0, v0), (q1, m1, v1), (q2, m2, v2) = rows
    assert q0 > q1 > q2
    w = (q1 - q2) / (q0 - q2)
    return m2 + w * (m0 - m2) - m1, v2 + w * (v0 - v2) - v1


def shell(q, b):
    v = b * b.sqrt() / 2
    return q, v / q, v


def echo_check(word, g, inside=False):
    # Reconstruct the actual transfer on six rails, stripping the common link phase.
    path = tuple(k for j in word for k in (1 - int(j), 3 + int(j)))
    back = tuple(i for i in reversed(path) for _ in range(3))
    w = np.eye(6, dtype=complex)
    for i in (() if inside else path + (1, 1, 3, 3) + back) + sky.ROUTE:
        v = (w[i] - w[i + 1]) * (1 - np.exp(-2j * g)) / 2
        w[i] -= v
        w[i + 1] += v
    assert np.linalg.norm(w.conj().T @ w - np.eye(6)) < 1e-12
    return abs(w[:2]) ** 2


def cap(r):
    return r.asin() - r * (1 - r * r).sqrt()


def run():
    with ctx.workprec(128):
        reg = sky.registration()
        assert sha256(DATA.read_bytes()).hexdigest() == PIN
        t = json.loads(DATA.read_text())
        assert t["source"] == reg["manifest"]
        n = t["trials"]
        eps = arb(51) / 100000
        assert 18 * (-2 * n * eps**2).exp() < arb(1) / 10**6
        exact = []
        sampled = []
        report = []
        ref = arb(3) / 4
        for row, r in zip(
            t["trials_by_radius"], (arb(19) / 32, ref, arb(7) / 8), strict=True
        ):
            q = (cap(ref) / cap(r)).root(3) ** 2 / 2
            b = q * r * r
            native = echo_check(row["word"], pi / 4)
            assert abs(echo_check(row["word"], pi / 4, True)[:, :2]).max() < 1e-13
            assert np.max(abs(native[:, 2:4] - np.eye(2) * float(r * r))) < 1e-13
            assert abs(float(q) - row["q"]) < 1e-13
            assert (
                abs(row["volume"] - float(2 * arb.pi() * q * q.sqrt() * cap(r))) < 1e-12
            )
            changed = echo_check(row["word"], pi / 6)
            assert np.max(abs(changed[:, 2:4] - native[:, 2:4])) > 0.01
            exact.append(shell(q, b))
            _, mu, v = exact[-1]
            # Only integer observer outcomes go into this second calculation.
            x = row["angular"]["X"]["counts"][0]
            z = row["angular"]["Z"]["counts"][0]
            assert sum(x) == sum(z) == n

            def band(num, mult=1):
                return arb(arb(num) / n, mult * eps)

            seen = band(x[0] + x[1])
            signed = band(z[0] - z[1], 2)
            returned = band(row["return_count"])
            assert seen.contains(q) and signed.contains(q * r)
            assert (signed * signed / seen).overlaps(returned) and returned.contains(b)
            sampled.append(shell(seen, returned))
            report.append(
                {
                    "word": row["word"],
                    "q": float(q),
                    "areal_radius": float(b.sqrt()),
                    "mu_zero_background": float(mu),
                    "background_multiplier": float(v),
                    "required_mass_in_hbar_over_cL": float(
                        mu * arb(2).log() / arb.pi()
                    ),
                    "conditional_inward_at_8_16": [float(mu / s**2) for s in (8, 16)],
                    "changed_rate_D_B_given_A": changed[:, 2].tolist(),
                }
            )
        d, h = contrast(exact)
        sd, sh = contrast(sampled)
        assert d > 0 and h < 0 and sd > arb("0.010") and sh < arb("-0.003"), (
            d,
            h,
            sd,
            sh,
        )
        return {
            "manifest": reg["manifest"],
            "survey_sha256": PIN,
            "draws_per_panel": n,
            "records": report,
            "chord_residual_mu": float(d),
            "chord_residual_background": float(h),
            "worst_case_error_floor_zero_background": float(d / 2),
            "draws_bounds": {
                "family_error": 1e-6,
                "mu_above": 0.010,
                "background_below": -0.003,
            },
            "reference_first_variation_mu": float((arb(1) / 2 * ref**2) ** 1.5 * 2),
        }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
