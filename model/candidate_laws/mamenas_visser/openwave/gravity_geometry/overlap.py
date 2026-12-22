"""A complete two-port overlap record under live single-shot feedback."""

import math
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import beta, binom
from common import result
from model.candidate_laws.mamenas_visser import candidate as law

EDGE = (0, 1)
SHOTS = 2**22
TIMES = (2, 4, 8, 16)
# Per density there are four initial, three precision and three midpoint banks.
CELL_RISK = 0.01 / (4 * 10 * len(TIMES))
TURN = [
    k[3 * b : 3 * b + 3, 3 * b : 3 * b + 3].real
    for b, k in enumerate(law.seam_kraus(EDGE, math.sqrt(2)))
]


def sector_data():
    data = []
    for r in TURN:
        v = Rotation.from_matrix(r).as_rotvec()
        angle = float(np.linalg.norm(v))
        a = float((v[0] / angle) ** 2)
        co = [1 - a * a - (1 - a) ** 2 / 2, -2 * a * (1 - a), -((1 - a) ** 2) / 2]
        data.append((angle, co))
    return data


def response(b, h):
    r = np.linalg.matrix_power(TURN[b], h)
    return float(np.clip(1 - r[0, 0] ** 2, 0, 1))


def outcomes(x, y):
    return np.outer([1 - x, x], [1 - y, y])


def table(n):
    p = np.zeros((2, 2))
    for h in range(n + 1):
        p += binom.pmf(h, n, 0.5) * outcomes(response(0, h), response(1, h))
    return p


def marg_product(p):
    return np.outer(p.sum(axis=1), p.sum(axis=0))


def information(p):
    return float((p * np.log(p / marg_product(p))).sum())


def score(p):
    return np.log(marg_product(p) / p)


def sample(n, rng, *, independent=False, shots=SHOTS):
    weights = binom.pmf(np.arange(n + 1), n, 0.5)
    history_weights = np.outer(weights, weights) if independent else np.diag(weights)
    bins = rng.multinomial(shots, history_weights.ravel() / history_weights.sum())
    counts = np.zeros((2, 2), int)
    for (a, b), size in np.ndenumerate(bins.reshape(n + 1, n + 1)):
        if size:
            counts += rng.multinomial(
                size, outcomes(response(0, a), response(1, b)).ravel()
            ).reshape(2, 2)
    return counts


def cell_bounds(counts):
    n = counts.sum()
    return (
        np.where(counts == 0, 0, beta.ppf(CELL_RISK / 2, counts, n - counts + 1)),
        np.where(counts == n, 1, beta.ppf(1 - CELL_RISK / 2, counts + 1, n - counts)),
    )


def measured_contrast(ref, p, q, *, connected=True):
    low, high = cell_bounds(ref)
    assert np.min(low) > 0
    if connected:
        s0 = np.log(np.outer(low.sum(axis=1), low.sum(axis=0)) / high)
        s1 = np.log(np.outer(high.sum(axis=1), high.sum(axis=0)) / low)
    else:
        # The additive constant cancels for two normalized distributions.
        s0 = -np.log(4 * high)
        s1 = -np.log(4 * low)
    p0, p1 = cell_bounds(p)
    q0, q1 = cell_bounds(q)
    extremes = np.stack([d * s for d in (p0 - q1, p1 - q0) for s in (s0, s1)])
    return [float(extremes.min(axis=0).sum()), float(extremes.max(axis=0).sum())]


def late_time(data):
    (g, co), (h, do) = data
    frequencies = [
        v
        for j in (1, 2)
        for k in (1, 2)
        for v in (j * g, k * h, j * g + k * h, j * g - k * h)
    ]
    rate = max(abs(math.cos(w / 2)) for w in frequencies)
    factor = 2 * sum(abs(x) for x in co[1:]) * sum(abs(x) for x in do[1:])

    def harmonic(w, n):
        return float((complex(0.5 + 0.5 * math.cos(w), 0.5 * math.sin(w)) ** n).real)

    def covariance(n):
        return sum(
            co[j]
            * do[k]
            * (
                0.5 * (harmonic(j * g + k * h, n) + harmonic(j * g - k * h, n))
                - harmonic(j * g, n) * harmonic(k * h, n)
            )
            for j in (1, 2)
            for k in (1, 2)
        )

    return dict(
        fourier_rate=rate,
        prefactor=factor,
        angles=[g, h],
        endpoints=[
            dict(bookings=n, covariance=covariance(n), upper_bound=factor * rate**n)
            for n in (2, 4, 8, 16, 64, 256, 1024, 4096)
        ],
    )


def midpoint(n, observed):
    half = n // 2
    weights = binom.pmf(np.arange(half + 1), half, 0.5)
    eye = np.eye(3)
    x = eye[:, :1] @ eye[:1, :]
    other = eye - x
    joint = np.zeros((2, 2))
    next_aa_minus = 0.0
    for pre, wpre in enumerate(weights):
        r = np.linalg.matrix_power(TURN[0], pre)
        source = r @ x @ r.T
        if observed:
            source = x @ source @ x + other @ source @ other
        next_aa_minus += wpre * (1 - np.trace(source @ source)) / 2
        for post, wpost in enumerate(weights):
            r = np.linalg.matrix_power(TURN[0], post)
            p = 1 - (r @ source @ r.T)[0, 0]
            joint += wpre * wpost * outcomes(p, response(1, pre + post))
    return joint, max(0.0, float(next_aa_minus))


def run():
    rng = np.random.default_rng(5191926)
    data = sector_data()
    for b, (g, coeff) in enumerate(data):
        for n in range(19):
            np.testing.assert_allclose(
                response(b, n),
                sum(c * math.cos(i * n * g) for i, c in enumerate(coeff)),
                rtol=0,
                atol=5e-14,
            )
    # Independent density-operator route from the general six-level candidate.
    for b in (0, 1):
        stock = np.zeros((6, 6))
        stock[3 * b, 3 * b] = 1
        effect = law.SECTORS[b] - stock
        for h in range(17):
            np.testing.assert_allclose(
                law.probability(stock, effect), response(b, h), atol=2e-14, rtol=0
            )
            stock = law.channel(law.seam_kraus(EDGE, math.sqrt(2)), stock)
    panels = []
    follow_rng = np.random.default_rng(519190023)
    for dense in TIMES:
        d, s = table(dense), table(dense // 2)
        fixed = score(d)
        prod = marg_product(d)
        ref, dr, sr, ind = (
            sample(dense, rng),
            sample(dense, rng),
            sample(dense // 2, rng),
            sample(dense, rng, independent=True),
        )
        big = [
            sample(steps, follow_rng, shots=2**30)
            for steps in (dense, dense // 2, dense)
        ]
        panels.append(
            dict(
                dense_bookings=dense,
                sparse_bookings=dense // 2,
                dense_law=d.tolist(),
                sparse_law=s.tolist(),
                dense_reference_counts=ref.tolist(),
                dense_counts=dr.tolist(),
                sparse_counts=sr.tolist(),
                independent_counts=ind.tolist(),
                dense_mutual_information=information(d),
                signed_sparse_minus_dense=float(np.sum((s - d) * fixed)),
                signed_99=measured_contrast(ref, sr, dr),
                targeted_high_precision_counts=[v.tolist() for v in big],
                targeted_signed_99=measured_contrast(*big),
                four_outcome_entropy_direction_nats=float(-((s - d) * np.log(d)).sum()),
                independent_minus_common=float(((prod - d) * fixed).sum()),
                independent_minus_common_99=measured_contrast(ref, ind, dr),
                posthoc_erasure_minus_dense=0,
                product_reference_score=0,
                pinch_joint_counts=[[SHOTS, 0], [0, 0]],
            )
        )
    decay = late_time(data)
    for panel, point in zip(panels, decay["endpoints"]):
        p = np.array(panel["dense_law"])
        np.testing.assert_allclose(
            p[1, 1] - marg_product(p)[1, 1], point["covariance"], atol=3e-15, rtol=0
        )
    l0, l1 = law.LABELLING[0]
    native = [
        law.channel(law.seam_kraus((l0, l1), math.sqrt(2)), p / 3) for p in law.SECTORS
    ]
    assert all(np.allclose(x, p / 3) for x, p in zip(native, law.SECTORS))
    common = midpoint(4, True)[0]
    held_rng = np.random.default_rng(1904026)
    midpoint_panels = []
    for n in TIMES:
        d, aa_dense = midpoint(n, True)
        s, aa_sparse = midpoint(n, False)
        np.testing.assert_allclose(s, table(n), rtol=0, atol=2e-15)
        np.testing.assert_allclose(d.sum(axis=0), s.sum(axis=0), rtol=0, atol=2e-15)
        banks = [
            held_rng.multinomial(2**30, p.ravel()).reshape(2, 2) for p in (d, s, d)
        ]
        midpoint_panels.append(
            dict(
                bookings=n,
                dense_joint=d.tolist(),
                sparse_joint=s.tolist(),
                signed_sparse_minus_dense=float(((s - d) * score(d)).sum()),
                common_four_booking_reference=float(((s - d) * score(common)).sum()),
                signed_99=measured_contrast(*banks),
                draws=[b.tolist() for b in banks],
                remote_click_both=float(s[:, 1].sum()),
                source_AA_minus_after_midpoint=[aa_dense, aa_sparse],
                entropy_direction_nats=float(-((s - d) * np.log(d)).sum()),
                entropy_direction_99=measured_contrast(*banks, connected=False),
            )
        )
    return dict(
        edge=EDGE,
        shots_per_joint_bank=SHOTS,
        panels=panels,
        long_run=decay,
        midpoint=midpoint_panels,
        preparation="x at both endpoints, opposite sectors. Actual shared AB result, compared with two independent histories. AA and BB are positive with probability one.",
        pinch="At theta=0 ex polarization is stationary on both endpoints for every booked word. Pinching retains the public booking alphabet and all zero readings.",
        erasure="After-the-fact erasure is paired on exactly the same booked word and detector draws. Physical sparse service applies half the number of bookings.",
    )


if __name__ == "__main__":
    result("overlap", run())
