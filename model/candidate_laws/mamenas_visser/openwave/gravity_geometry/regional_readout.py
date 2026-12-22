"""Compare all three native SWAP signs with a phase-resolved source instrument."""

from math import comb, cos, pi, sin
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import beta
from common import result
from overlap import TIMES, TURN, measured_contrast, midpoint, outcomes, score
from model.candidate_laws.mamenas_visser import candidate as law

EYE = np.eye(3)
X = EYE[:, 0]
AXIS = Rotation.from_matrix(TURN[0]).as_rotvec()
AXIS /= np.linalg.norm(AXIS)
V = np.cross(AXIS, X)
V /= np.linalg.norm(V)
P = np.outer(X, X)
CROSS = np.outer(X, V) + np.outer(V, X)
ANALYZER = (X + V) / np.sqrt(2)
ANGLE = pi / 8
BANK = 2**26


def pinch(a, rho):
    d = np.outer(a, a)
    return d @ rho @ d + (EYE - d) @ rho @ (EYE - d)


def words(n, family):
    """An entry represents all ordered words with these three counts."""
    k = n // 2
    boundary, table = {}, np.zeros((2, 2))
    quadrature, spectra = 0.0, np.zeros(3)
    exact_energy = 1j * law.hat(AXIS)
    effects = [
        (exact_energy @ exact_energy - exact_energy) / 2,
        EYE - exact_energy @ exact_energy,
        (exact_energy @ exact_energy + exact_energy) / 2,
    ]
    for h in range(k + 1):
        pre = np.linalg.matrix_power(TURN[0], h)
        source = pre @ P @ pre.T
        if family in ("minus", "plus"):
            sign = 1 if family == "plus" else -1
            local = cos(ANGLE) * X + sign * sin(ANGLE) * V
            source = pinch(pre @ local, source)
        elif family == "fixed_x":
            source = pinch(X, source)
        elif family != "omit":
            raise ValueError(family)
        hw = comb(k, h) * 0.5**k
        q = float(np.clip((1 - np.trace(source @ source)) / 2, 0, 1))
        if family in ("minus", "plus"):
            np.testing.assert_allclose(q, 1 / 8, rtol=0, atol=2e-15)
            q = 1 / 8
        if family == "omit" or (h == 0 and family == "fixed_x"):
            assert q < 2e-15
            q = 0.0
        co = pre @ ANALYZER
        quadrature += hw * (co @ source @ co)
        spectra += hw * np.array([np.trace(source @ e).real for e in effects])
        for j in range(k + 1):
            post = np.linalg.matrix_power(TURN[0], j)
            remote = np.linalg.matrix_power(TURN[1], h + j)
            each = outcomes(1 - (post @ source @ post.T)[0, 0], 1 - remote[0, 0] ** 2)
            jw = comb(k, j) * 0.5**k
            table += hw * jw * each
            for m in range(k + 1):
                number = comb(k, h) * comb(k, j) * comb(k, m)
                single = 0.5**n * q**m * (1 - q) ** (k - m)
                boundary[h, j, m] = (number, single)
    np.testing.assert_allclose(sum(a * b for a, b in boundary.values()), 1, atol=3e-15)
    return boundary, table, quadrature, spectra


def entropy_direction(a, ref):
    value = 0.0
    for key, (number, p) in a.items():
        _, r = ref[key]
        if r > 0:
            value -= number * (p - r) * np.log(r)
        elif p > 0:
            raise ValueError("direction leaves reference support")
    return float(value)


def transfer(n):
    slope = np.zeros((2, 2))
    for h in range(n + 1):
        mat = np.linalg.matrix_power(TURN[0], h)
        remote = np.linalg.matrix_power(TURN[1], h)
        dx = (mat @ CROSS @ mat.T)[0, 0]
        b = remote[0, 0] ** 2
        slope += comb(n, h) * 0.5**n * np.outer([dx, -dx], [b, 1 - b])
    return slope


def limits(k):
    # Four midpoint proportions per length would also fit this familywise ledger.
    risk = 0.01 / (4 * len(TIMES))
    return np.array(
        [beta.ppf(risk / 2, k, BANK - k + 1), beta.ppf(1 - risk / 2, k + 1, BANK - k)]
    )


def run():
    rng = np.random.default_rng(91019027)
    rows = []
    for n in TIMES:
        minus, plus, fixed, omit = [
            words(n, name) for name in ("minus", "plus", "fixed_x", "omit")
        ]
        ref, target = minus[1], plus[1]
        assert minus[0] == plus[0]
        np.testing.assert_allclose(plus[3], minus[3], atol=2e-14)
        np.testing.assert_allclose(fixed[1], midpoint(n, True)[0], rtol=0, atol=5e-15)
        np.testing.assert_allclose(omit[1], midpoint(n, False)[0], rtol=0, atol=5e-15)
        # Separately calibrated quadrature; every held terminal cell is then predicted.
        contrast = plus[2] - minus[2]
        gradient = transfer(n)
        np.testing.assert_allclose(contrast * gradient, target - ref, atol=3e-15)
        qcounts = [int(rng.binomial(BANK, a[2])) for a in (plus, minus)]
        qlo, qhi = [limits(c) for c in qcounts]
        qinterval = [qlo[0] - qhi[1], qlo[1] - qhi[0]]
        banks = [
            rng.multinomial(BANK, t.ravel()).reshape(2, 2) for t in (ref, target, ref)
        ]
        observed = (banks[1] - banks[2]) / BANK
        # Simultaneous Hoeffding interval for the held contrast of two means.
        width = np.sqrt(np.log(2 * 4 * len(TIMES) / 0.01) / BANK)
        lo, hi = np.sort([q * gradient for q in qinterval], axis=0)
        assert np.all(observed + width >= lo) and np.all(observed - width <= hi)
        bp = minus[0]
        raw = np.array([a * b for a, b in bp.values()])
        raw_counts = [rng.multinomial(BANK, raw) for _ in range(2)]
        keys = list(bp)
        # Keep counts also for the registered time-ordered distinction via sufficient statistics.
        weights = [(n0, p) for n0, p in fixed[0].values() if p]
        rows.append(
            dict(
                bookings=n,
                mirror_complete_word_tv=0,
                mirror_midpoint_quadrature=[plus[2], minus[2]],
                midpoint_yes=qcounts,
                midpoint_contrast_99=qinterval,
                energy_law_both=minus[3].tolist(),
                fewer_interrogations_boundary_entropy_direction=entropy_direction(
                    omit[0], fixed[0]
                ),
                fewer_interrogations_terminal_entropy_direction=float(
                    -np.sum((omit[1] - fixed[1]) * np.log(fixed[1]))
                ),
                fixed_full_word_entropy=float(
                    -sum(k * p * np.log(p) for k, p in weights)
                ),
                mirror_word_bins_h_j_m=[list(k) for k in keys],
                mirror_boundary_counts=[a.tolist() for a in raw_counts],
                terminal_reference=ref.tolist(),
                terminal_contrast=(target - ref).tolist(),
                terminal_counts=[b.tolist() for b in banks],
                terminal_contrast_99_halfwidth=width,
                midpoint_predicted_terminal_contrast=(
                    gradient * ((qcounts[0] - qcounts[1]) / BANK)
                ).tolist(),
                terminal_entropy_direction=float(-np.sum((target - ref) * np.log(ref))),
                terminal_entropy_99=measured_contrast(*banks, connected=False),
                connected_direction=float(np.sum((target - ref) * score(ref))),
                connected_99=measured_contrast(*banks),
            )
        )
    return dict(seed=91019027, shots_per_bank=BANK, edge=[0, 1], rows=rows)


if __name__ == "__main__":
    result("regional-readout", run())
