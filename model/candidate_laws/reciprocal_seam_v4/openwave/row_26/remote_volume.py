"""Which passive P0 stopping records could support fixed-volume stationarity?"""

from fractions import Fraction
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np

from . import joined_probes as j

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**12


def swap_rates():
    n = j.n
    real = n.powers()[0][j.MODES]
    x = 42 * real - real.trace(axis1=1, axis2=2)[:, None, None] * n.EYE.astype(object)
    out = []
    for a, b, c in n.REGIONS:
        op = n.swap(a + b) + n.swap(b + c) + n.swap(c + a)
        out.append([Fraction(int(np.sum(y * op.T)), 42**2 * n.DEN) for y in x])
    return np.array(out)


def entropy_rows(sigma, w):
    def value(a):
        return arb(a.numerator) / a.denominator

    def integer(z):
        b = round(float(z) * SCALE)
        assert abs(z * SCALE - b) < 1
        return b

    with ctx.workprec(128):
        k = 3 * arb(3).log() / 10
        d = arb(2).log() + k
        return np.array(
            [
                [
                    integer(d * value(s) / 6 + k * value(t))
                    for s, t in zip(i, h, strict=True)
                ]
                for i, h in zip(sigma, w, strict=True)
            ],
            dtype=object,
        )


def inverse_bound(a, norm, tail=None):
    """Find a right inverse then verify the stated bounds in integer arithmetic."""
    x = (
        np.rint(np.linalg.pinv(a.astype(float) / SCALE) * 10**5)
        .astype(np.int64)
        .astype(object)
    )
    gap = a @ x - np.eye(len(a), dtype=int).astype(object) * 10**17
    assert (gap**2).sum() < 10**26
    assert (x**2).sum() < (norm * 10**5) ** 2
    assert Fraction(1, 10000) + norm * a.shape[1] * Fraction(2, 10**9) < Fraction(3, 4)
    if tail is not None:
        # Square matrices only. Hidden source bound uses X A, not A X.
        assert a.shape[0] == a.shape[1]
        assert (
            (x @ a - np.eye(len(a), dtype=int).astype(object) * 10**17) ** 2
        ).sum() < 10**26
        assert (x[:, -1] ** 2).sum() < (tail * 10**5) ** 2


def report():
    doc = json.loads(j.OUT.read_bytes())
    assert (
        doc["unit"] == 1 / SCALE
        and doc["held_index"] == 3
        and doc["marks"] == list(j.MARKS)
    )
    m = np.insert(np.array(doc["training"], dtype=object), 3, doc["held"], axis=0)[
        :, 1:
    ]
    sigma = swap_rates()
    z = entropy_rows(sigma, j.switches())
    # 40 available rows by mark 47. Appending either entropy score raises rank.
    for row in z:
        inverse_bound(np.vstack([m[:40], row]), 9100000, 27000)
    # On the cosine subspaces isolate G. B has the early one-sign rule.
    for k in (4, 20):
        c = np.arange(0, 2 * k, 2)
        inverse_bound(np.vstack([m[: k - 2, c], z[0, c]]), 270000)
        inverse_bound(m[:k, c], 4700000)
    # The first two stops may determine the matched 4 directions.
    # Across all 41 drives, one CAN reproduce a desired response after 21
    # stops, by design. Display the resulting gain as a circular control.
    cal = np.delete(m, 3, axis=0).astype(float) / SCALE
    coeff = np.linalg.solve(cal.T, (z.astype(float) / SCALE).T).T
    assert np.max(abs(coeff @ cal - z.astype(float) / SCALE)) < 1e-12
    return dict(
        release=doc["release"],
        manifest_sha256=doc["manifest_sha256"],
        ends=j.n.REGIONS,
        units="nats per unit dial",
        columns=doc["columns"][1:],
        sigma=[[str(v) for v in row] for row in sigma],
        dZ_times_1e12=z.tolist(),
        first_sufficient_mark=dict(
            B_cosines=8, G_first_four_cosines=9, G_all_cosines=25, both_general=48
        ),
        lower_abs_derivative_per_unit_l2="1/108000 on the common invisible line through mark 47",
        constructed_score_l1=[round(float(x), 4) for x in np.sum(abs(coeff), axis=1)],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
