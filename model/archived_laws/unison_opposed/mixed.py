"""Motion from balanced comparisons and one independent incoming product."""

from .contact import err, mag, blind, powers, E
import numpy as np
from ..unison import versions
from ..unison_tally.meters import require
from .wave import align


def score(a, h, cut, n, b):
    # The input product and the fringes are the only detector values here.
    R, pred = blind(a, h, n, b)
    rt = mag(R)
    w = mag(R.sum(2))
    epsilon = 2 * np.sqrt(3) * E
    plain = w * w
    interval = plain + 4 * n * n * cut**2
    dc = err(w, 2 * epsilon) + 4 * n * n * err(cut, E)
    delta = interval - rt.sum(2) ** 2
    de = dc + err(rt.sum(2), 2 * epsilon)
    require(np.all(delta >= -de), "interval inequality")
    result = dict(seams=int(w.size), different=int((delta > de).sum()))
    if pred is None:
        return result, (plain, interval, dc, None)
    total, dn, squared, ds = pred
    require((total >= -dn - 1.0e-10).all() and (squared >= -ds).all(), "power")
    norm = total.sum(2)
    motion = norm**2 - interval
    limit = err(norm, 2 * dn) + dc
    require((motion >= -limit).all(), "net squared sign")
    # Alternative using just the relative sign from a comparison.
    # Return no bit if the detector interval crosses the decision line.
    i, j = total.transpose(2, 0, 1)
    x, y = rt.transpose(2, 0, 1)
    z = i * j - (R[:, :, 0] * R[:, :, 1]).sum(2) - 2 * n * n * cut**2
    dz = (
        dn * (abs(i) + abs(j) + dn)
        + epsilon * (x + y + epsilon)
        + 2 * n * n * err(cut, E)
        + 1e-10
    )
    sign = np.where(z > dz, 1, np.where(z < -dz, -1, 0))
    low = np.sqrt(np.maximum(0, squared - ds))
    high = np.sqrt(np.maximum(0, squared + ds))
    left, right = low.transpose(2, 0, 1)
    u, v = high.transpose(2, 0, 1)
    same = np.stack([left + right, u + v])
    oppose = np.stack(
        [
            np.maximum.reduce([left - v, right - u, np.zeros_like(u)]),
            np.maximum(u - right, v - left),
        ]
    )
    require(np.all(same[0] <= same[1]) and np.all(oppose[0] <= oppose[1]), "bounds")
    result.update(
        same=int((sign > 0).sum()),
        opposite=int((sign < 0).sum()),
        tie=int((sign == 0).sum()),
        distinct=int((same[0] > oppose[1]).sum()),
        resolved=int((motion > limit).sum()),
        negative=int((motion < 0).sum()),
    )
    return result, (
        plain,
        interval,
        dc,
        (norm, 2 * dn, motion, limit, sign, same, oppose),
    )


def check(report, hidden, N, J):
    # Check the blind prediction against two independent endpoint powers.
    plain, interval, dc, extra = hidden
    norm = N.sum(axis=2)
    shift = J.sum(axis=2)
    d = 4 * E
    expected = norm**2 - shift**2
    tol = err(norm, d) + err(shift, d)
    require((abs(interval - expected) <= dc + tol).all(), "corrected")
    # Use the same error bound for the uncorrected rule, giving it
    # at least as much latitude as the corrected one.
    report["fail"] = int((abs(plain - expected) > dc + tol).sum())
    if extra is None:
        return report
    estimate, dn, motion, limit, sign, same, oppose = extra
    require((abs(estimate - norm) <= d + dn + 1e-11).all(), "magnitude")
    require((abs(motion - shift**2) <= limit + err(shift, d)).all(), "motion")

    def ok(pair):
        return (pair[0] <= abs(shift) + d + 1e-10) & (abs(shift) <= pair[1] + d + 1e-10)

    take = ok(same)
    alt = ok(oppose)
    require(
        (((sign >= 0) & take) | ((sign <= 0) & alt)).all(), "decision excludes truth"
    )
    require(
        ((sign == 0) | (abs(J).min(2) <= 2 * E) | (sign == np.sign(J.prod(2)))).all(),
        "parity",
    )
    report.update(
        opposite_excluded=int((((sign > 0) & ~alt) | ((sign < 0) & ~take)).sum()),
        separated=int(((sign != 0) & (same[0] > oppose[1])).sum()),
    )
    return report


def read(info, tape, name, arm):
    lab = tape["lab"]
    rows, m, _ = lab.shape
    out = dict(rows=int(rows))
    if rows < 4:
        return out, {}
    near, rev, where, dist = align(info, lab, 28)
    here = np.arange(m)
    bank = lab[where[1:], here, -27:].reshape(rows - 2, m, 9, 3) * 1e-6
    ar, ai, br, bi, cut = bank[:, :, :5, :].transpose(2, 0, 1, 3)
    a = ar + 1j * ai
    h = br + 1j * bi
    b = np.sin(versions.THETA if name == "spindle" else 0)
    n = np.sqrt(1 - b * b)

    def pair(x, y):
        return np.stack([x, y], axis=-1)

    def test(i, k):
        j = near[i, k]
        t = rev[i, k]
        A = pair(a[:, j, t], h[:, j, t])
        B = pair(h[:, i, k], a[:, i, k])
        area = cut[:, i, k]
        require(np.array_equal(area, cut[:, j, t]), "shared determinant")
        report, hidden = score(A, B, area, n, b)
        u, v, x, y = bank[:, :, 5:, :].transpose(2, 0, 1, 3)
        U = pair(u[:, i, k], v[:, i, k])
        V = pair(v[:, j, t], u[:, j, t])
        X = pair(x[:, j, t], y[:, j, t])
        Y = pair(y[:, i, k], x[:, i, k])
        report["turn"], report["speed"] = powers(U, V, X, Y)
        lo, hi = report["turn"]
        require(
            lo - 1.0e-10 <= np.arcsin(b) <= hi + 1.0e-10
            and report["speed"] <= n + 1.0e-10,
            "turn",
        )
        require(np.max(abs(X - V - U + Y)) <= 4 * E + 1e-10, "two power receipts")
        return check(report, hidden, U + V, X - V)

    out.update(near=test(np.array([0]), np.array([0])), peer=int(near[0, 0]))
    if dist is not None:
        out.update(joint=test(*np.where(here[:, None] < near)))
    return out, {}
