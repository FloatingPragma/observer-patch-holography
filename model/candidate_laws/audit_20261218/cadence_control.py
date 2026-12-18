"""Test the archived Cadence v4 L2 tape against two claims in its specification.

Success reproduces the counterexamples. Run from the repository root with
python3 -B -m model.candidate_laws.audit_20261218.cadence_control
"""

import hashlib
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.cadence import decoder, law


TAPE = (Path(__file__).resolve().parents[1] / "cadence" / "records"
        / "level2_pure_1bit_480seam_tape.npz")
DIGEST = "a7d4a463144223a79eea1fcf719b565b7f49958872a581ba07e4b08b5e902dae"


def first_beat(w, projection):
    """Compare the variance of the random mean with the reported variance gap."""
    # Initial flux, conditional means and q,p covariance vanish. All flags
    # are independent fair signs. Each projected innovation has variance one.
    np.testing.assert_allclose(projection @ projection.T, np.eye(len(w)), atol=1e-11)
    h, gamma, eta = law.CORNER_STEP_H, law.SEAM_FLAG_GAMMA, law.COOLING_RATIO_ETA
    omega = law.LOCAL_THERMAL_OMEGA
    s00 = 1 - h**2 * w / 2
    s01 = h * (1 - h**2 * w / 4)
    vq = 1.5 * (s00**2 / omega + s01**2 * omega)
    vp = 1.5 * ((h * w)**2 / omega + s00**2 * omega)
    v_seam = (projection**2).T @ (w * (vq + eta**2 * vp))
    attenuation = np.exp(-2 * gamma**2 * v_seam).mean()
    g = gamma * np.sqrt(w)
    mean_variance = np.zeros_like(w)
    for _ in range(8):
        k = attenuation * g * (2 * vq - eta)
        mean_variance += k**2 / 8
        vq += (-2 * eta * g**2 * vq + (eta * g)**2 - k**2) / 8
    moment = law.discrete_1bit_cptp_covariances(w, projection, 1)
    np.testing.assert_allclose(vq, moment["vq_cond"], atol=1e-13, rtol=0)
    gap = moment["vq_uncond"] - moment["vq_cond"]
    if not np.all(mean_variance - gap > 1e-5):
        raise AssertionError("Expected the first-beat variance discrepancy on every mode")
    return dict(largest_eigenvalue=float(w[-1]), variance_of_mean=float(mean_variance[-1]),
                reported_variance_gap=float(gap[-1]),
                min_discrepancy=float(np.min(mean_variance - gap)))


def audit():
    if hashlib.sha256(TAPE.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("The L2 file differs from the audited v4 archive")
    with np.load(TAPE, allow_pickle=False) as z:
        y = z["Y_phi_int16"][0]
        scale = float(z["Y_scale"])
        loops = np.split(z["corner_loops_flat"], z["corner_loops_ptr"][1:-1])
        ops = decoder.build_dual_operators_from_topo(
            dict(corner_loops=loops, ei=z["ei"], ej=z["ej"], n_cells=int(z["n_cells"])))
    # Same sharp reader as L0, rounded with the L2 code width.
    eigenvalues = law.local_fock_ops(64, np.sqrt(6))[0]
    codes = np.rint(eigenvalues / scale).astype(np.int16)
    stats = [len(y), len(np.unique(y)), int((y == 0).sum()),
             int(np.isin(y, codes).sum()), int(np.diff(codes).min())]
    np.testing.assert_array_equal(stats, [6144, 77, 220, 1712, 3])
    if np.intersect1d(codes, codes + 1).size or 0 in codes:
        raise AssertionError("Sharp alphabet changed")
    w, projection = ops["w_vals"][1:], ops["P_s2m"]
    moment = law.discrete_1bit_cptp_covariances(w, projection, 40)
    sigma = float(np.sqrt(ops["e_all"][0, 1:]**2 @ moment["vq_cond"]))
    # Pinsker's inequality under a one-bin Gaussian translation, then
    # contraction under rounding and mixing. The sharper result uses sigma.
    if sigma <= 0.4 or scale != 0.05:
        raise AssertionError("Check the translation bound for the new detector")
    return dict(sha256=DIGEST, corner=0, trials=stats[0], distinct_codes=stats[1],
                zero_count=stats[2], on_sharp_spectrum=stats[3], min_code_gap=stats[4],
                terminal_sigma=sigma, tv_lower_bound=(1 - scale / (2 * 0.4)) / 2,
                first_beat_largest_mode=first_beat(w, projection))


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
