"""Two successive loop likelihoods on one delivered history, without a shared ruler."""

import json
from math import log, sqrt, pi

import numpy as np

from ...unison_reply import front, packet
from ...unison_spindle import spacing
from ...unison_thread.one_write import scale
from .. import optical
from . import acquire, third

K = 3 * sqrt(3) * 20 / (16 * pi) * 2 / 9
CHORD = sqrt(2 - 2 * sqrt((5 - sqrt(5)) / 10))
CUT = log(100)
# Refinement below this product is unnecessary for the optical question.
START = 440
REFINE = 4
BUFFER = log(150)


def bounds(mesh, force, gain0, gain1, data, cap):
    """Pure second derivative bounds on the third negative log likelihood."""
    incidence = np.zeros((mesh.corners, len(gain0)))
    for c, edges, _ in mesh.rings:
        incidence[c[:, None], edges] = 1
    if not (np.all(incidence.sum(1) == 5) and np.all(incidence.sum(0) == 2)):
        raise ValueError("expected a closed L0")
    n = np.linalg.norm(force, axis=(-1, -2))
    out = []
    for product in (True, False):
        a = n if product else sqrt(30) * abs(gain0)
        ring = incidence @ a
        b = 1.2 * incidence.T @ ring
        b2 = 1.2 * incidence.T @ (ring**2)
        fixed = n + 2.4 * sqrt(5) if product else sqrt(30) * abs(gain0 + gain1)
        speed = incidence @ (a + fixed + cap * b)
        accel = speed**2 + incidence @ (cap * b2 + (2 * b if product else 0))
        error = np.linalg.norm(data, axis=1) + sqrt(13)
        out.append(float(np.sum(3 * speed**2 + error * sqrt(3) * accel) / 3))
    return out


def likelihood_grid(blocks, angles):
    # Fixed grid vectorized over p, independent check against spacing.likelihood.
    loglike = np.zeros((len(blocks[0][3]), len(angles)))
    for _, m, y, v, _ in blocks:
        phases = np.exp(1j * m[:, None] * angles)
        loglike += ((v * y.conj()) @ phases).real / 3
        loglike -= np.sum(abs(v) ** 2, axis=1, keepdims=True) / 6
    return loglike


def corners(values):
    pairs = np.minimum(values, np.roll(values, -1, axis=1))
    return np.minimum(pairs[1:], pairs[:-1])


def fit(info, tape):
    """Use the delivered first two currents and the next two loop readings only."""
    mesh, g, u, f, w = scale.calibrated(info, tape)
    jac = front._gains(mesh, front._words(info)[:2], tape["lab"][:2])
    np.testing.assert_array_equal(g, jac[0])
    j = jac[1]
    grid = np.linspace(0, 2, 3 * spacing.COUNT + 1)
    angles = np.arange(spacing.PHASES) * (2 * pi / spacing.PHASES)
    blocks = list(spacing.curves(mesh, u, f, w, tape["rate"][1], grid))
    keep = np.ones(mesh.corners, bool)
    chi = spacing.loss(blocks, keep, 144, 1 / 18)
    nominal = sum(np.sum(abs(y) ** 2) for _, _, y, _, _ in blocks) / 6 - chi / 2
    scores, _, cp, ca = spacing.likelihood(blocks, keep)
    loss = nominal - likelihood_grid(blocks, angles)
    np.testing.assert_allclose(loss.min(1), nominal - scores, atol=1e-10, rtol=0)

    def margin(x, y):
        return (x * grid[1] ** 2 + y * angles[1] ** 2) / 8 + spacing.MARGIN

    m1 = margin(cp, ca)
    first = corners(loss) - m1
    hi = int(np.nonzero(first <= CUT)[0].max() + 1)
    pmax = float(grid[hi])
    # Also evaluate cells just beyond the exclusion line to avoid relying
    # on an almost vanishing first-look margin in the optical comparison.
    cap = float(grid[np.nonzero(first <= BUFFER)[0].max() + 1])
    y = tape["rate"][2]

    def loss2(p, angle):
        readings, _ = third.predict(mesh, g, j, u, f, p, angle)
        return np.sum((y - readings) ** 2, axis=(1, 2)) / 6

    ref = loss2([1 / 9], [1 / 18])[0]

    cells = first <= BUFFER
    cells[:START] = False
    touching = cells | np.roll(cells, 1, axis=1)
    selected = np.zeros(loss.shape, dtype=bool)
    selected[:-1] |= touching
    selected[1:] |= touching
    ix, ia = np.where(selected)
    joint = np.full_like(loss, np.inf)
    joint[ix, ia] = loss[ix, ia] + loss2(grid[ix], angles[ia]) - ref
    hess = bounds(mesh, f, g, j, y, cap)
    m2 = margin(*hess)
    final = first.copy()
    final[cells] = np.maximum(first[cells], corners(joint)[cells] - m1 - m2)
    # Resolve the borderline rectangles by tighter angular interpolation.
    a, b = np.where(cells & (final <= BUFFER) & (final + m1 + m2 >= CUT))
    fine_margin = (
        hess[0] * grid[1] ** 2 + hess[1] * (angles[1] / REFINE) ** 2
    ) / 8 + spacing.MARGIN

    def fine_corner(idx, phi):
        z = loss2(grid[idx], phi) - ref - chi / 2
        for _, mult, obs, v, _ in blocks:
            z += (
                np.sum(
                    abs(v[idx] * np.exp(1j * mult * phi[:, None]) - obs) ** 2, axis=1
                )
                / 6
            )
        return z

    floor = np.minimum(joint[a, b], joint[a + 1, b])
    for frac in range(1, REFINE + 1):
        phi = angles[b] + angles[1] * frac / REFINE
        floor = np.minimum(
            floor, np.minimum(fine_corner(a, phi), fine_corner(a + 1, phi))
        )
    final[a, b] = np.maximum(final[a, b], floor - m1 - fine_margin)
    final_hi = int(np.nonzero(final <= CUT)[0].max() + 1)
    upper = float(grid[final_hi])
    minimum = sqrt(K / upper)

    def trial(d):
        cutoff = K * d**2
        ids = grid[1:] >= cutoff
        return dict(
            chord=d,
            p_required=cutoff,
            first_floor=float(first[ids].min()),
            sequential_floor=float(final[ids].min()),
            **optical.threshold(minimum, d, 2, 2),
        )

    return dict(
        cut=CUT,
        components=[48, 48],
        reference_chi2=[chi, float(2 * ref)],
        p_max_first=pmax,
        p_max_two_looks=upper,
        radius_first=sqrt(K / pmax),
        radius_floor=minimum,
        grid=[len(grid) - 1, len(angles)],
        start=float(grid[START]),
        cells=int(cells.sum()),
        corners=len(ix),
        second_bounds=hess,
        margins=[m1, m2, fine_margin],
        cap=cap,
        buffer=BUFFER,
        refined=len(a),
        subdivisions=REFINE,
        sharp=trial(CHORD),
        projection=trial(2 / sqrt(5)),
    )


def report():
    name, (i, t, _) = next(acquire.load())
    return dict(receipt=packet.digest(acquire.BOOK), name=name, **fit(i, t))


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
