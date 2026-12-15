"""Certify rank by selected gradients of the conditional source scores."""

from functools import cache
from itertools import combinations_with_replacement
import json
from pathlib import Path

from flint import acb, arb, arb_mat, ctx
import numpy as np

from . import spot_metric as m


OUT = Path(__file__).with_suffix(".json")
CASES = ((4, 0), (4, 6), (5, 0), (5, 3))


def launch():
    """Value and three tangents of the calibrated pure launch, unnormalised."""
    # Cholesky rows of the port Gram matrix. Use ABCDF in that order.
    d = 1 / arb(5).sqrt()
    e = (1 - d * d).sqrt()
    f = (-d - d * d) / e
    frame = np.array(
        [[arb(1), 0, 0], [-d, e, 0], [-d, f, (1 - d * d - f * f).sqrt()]], dtype=object
    )
    a, b, c = frame
    sites = np.array([a, 0 * a, b, b - a, c])
    x = (4 * a + 2 * b - c) * 5 / (21 - 4 * d)
    xyz = np.column_stack((np.ones(5, int), sites, (sites * sites).sum(1)))
    # The neutral amplitudes in pilot() are Gaussian dyadics.
    pilot = 64 * m.pilot()
    assert np.array_equal(pilot, np.rint(pilot))
    t = arb_mat([[int(v) for v in row] for row in pilot])
    jets = np.vstack(
        (
            np.r_[1, x, x @ x],
            np.column_stack((np.zeros(3, int), np.eye(3, dtype=int), 2 * x)),
        )
    )
    bary = arb_mat(xyz.tolist()).inv()
    vals = (arb_mat(jets.tolist()) * bary).tolist()
    targets = arb_mat([row + row[1:] + [0] for row in vals])
    z = (targets * t.inv().transpose() * 64).tolist()
    return np.array([[acb(row[i], row[i + 5]) for row in z] for i in range(5)])


def rates(tag, j):
    """Direct parity launches with the integer electric prices on every word."""

    @cache
    def turn(a, b):
        # One nontrivial two-word block and its full electric phase.
        d, g = arb(b - a) / 216, arb.pi() / 4
        w = (g * g + d * d).sqrt()
        phase = acb(0, -arb(a + b) / 216 - g).exp()
        t = acb(0, w.sin() / w)
        return phase * (w.cos() + t * d), phase * t * g

    initial = launch()
    out = {cut: np.full((2, 9, 4), arb(0)) for cut in range(9, 13)}
    for left, right in combinations_with_replacement((1, 2, 3), 2):
        s = m.chart(left, right, tag, j)
        price = [sum(x * x for x in field) for field in s.fluxes]
        first, where = m.starts(s, tag, left, right)
        other = m.starts(s, tag, right, left)[0]
        for odd in range(1 + int(left != right)):
            weight = arb(1) / (3 if odd else 6)
            starts = np.argmax(first, axis=0)
            psi = {int(i): v for i, v in zip(starts, initial, strict=True)}
            if left != right:
                weight /= 2
                for i, v in zip(np.argmax(other, axis=0), initial, strict=True):
                    psi[int(i)] = -v if odd else v
            for t in range(1, 12):
                # For disjoint contacts, the first block moving the tag
                # absorbs its diagonal price. Otherwise apply it at the end.
                contacts = s.layers[t % 5]
                touched = {m.NAMES.index(c) for n in contacts for c in m.PAIRS[n]}
                for n in contacts:
                    nxt = {}
                    for i, v in psi.items():
                        k = int(s.swaps[n, i])
                        if i == k:
                            nxt[i] = v
                            continue
                        a, b = (
                            turn(price[i], price[k])
                            if where[i] != where[k]
                            else turn(0, 0)
                        )
                        nxt[i] = nxt.get(i, 0) + v * a
                        nxt[k] = nxt.get(k, 0) + v * b
                    psi = nxt
                for i in psi:
                    if where[i] not in touched:
                        psi[i] = psi[i] * acb(0, -arb(price[i]) / 108).exp()
                if t + 1 in out:
                    for i, v in psi.items():
                        z = weight * v[0].conjugate()
                        out[t + 1][odd, where[i]] += np.array(
                            [
                                (a * z).real * (1 if k == 0 else 2)
                                for k, a in enumerate(v)
                            ]
                        )
    return out


def gradient(rates):
    """The conditional source score uses s=(p_launch + 1/3)/2."""
    even, odd = rates
    base, slope = (2 * even + odd) / 3, 2 * (odd - even)
    assert all(x > 0 for x in base[:, 0])
    return (slope[:, 1:] - base[:, 1:] * (slope[:, :1] / base[:, :1])) / base[:, :1]


def minor(rows):
    value = arb_mat(rows.tolist()).det()
    centre = round(float(value), 9)
    assert abs(value - arb(str(centre))) < arb("1e-9")
    # Also tolerate absolute 1e-5 errors per reconstructed score derivative.
    noisy = [[x + arb(0, "1e-5") for x in row] for row in rows]
    assert (arb_mat(noisy).det() * value) > 0
    return centre


def check_frequency_error(rates):
    # Axial interpolation has absolute weight sum 18/(12*0.018) < 84.
    # Assume both arms' calibrated masses have absolute error <= 1e-6.
    even, odd = rates
    e = arb(0, "1e-6")
    err = np.array([e] + [84 * e] * 3)
    base = (2 * even + odd) / 3 + err
    slope = 2 * (odd - even) + 24 * err
    assert all(x > 0 for x in base[:, 0])
    grad = (slope[:, 1:] - base[:, 1:] * slope[:, :1] / base[:, :1]) / base[:, :1]
    assert abs(arb_mat(grad[[2, 3, 6]].tolist()).det()) > arb(".08")


def report():
    cases = []
    with ctx.workprec(128):
        combined = []
        for tag, j in CASES:
            data = rates(tag, j)
            check_frequency_error(data[12])
            grads = {cut: gradient(z) for cut, z in data.items()}
            if j == 0:
                combined.extend(grads[9][[3] if tag == 4 else [3, 6]])
            half = data[9].copy()
            half[:, 3] /= 2
            half[:, 0] += half[:, 3]
            merged = data[10].copy()
            merged[:, 3] += merged[:, 0]
            cases.append(
                dict(
                    tag=tag,
                    initial_GH=j,
                    dg_zx_9_10_11=[
                        minor(grads[t][[3, 6]][:, [2, 0]]) for t in range(9, 12)
                    ],
                    cdg_12=minor(grads[12][[2, 3, 6]]),
                    half_d_to_a_9=minor(gradient(half)[[0, 3, 6]]),
                    d_with_a_10=minor(
                        gradient(np.delete(merged, 0, axis=1))[[2, 5, 6]]
                    ),
                )
            )
        return dict(
            scope="Conditional source score gradients in preparation coordinates at the pilot centre.",
            manifest_sha256=m.reg.DIGEST,
            launch_cut=1,
            determinant_rounding=1e-9,
            derivative_error_per_entry=1e-5,
            cdg_12_abs_lower_at_mass_error_1e_6=0.08,
            separate_tags_d4_d5_g5_9=minor(np.array(combined)),
            cases=cases,
        )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
