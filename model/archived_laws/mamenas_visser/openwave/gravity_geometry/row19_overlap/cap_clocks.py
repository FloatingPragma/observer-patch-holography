"""Do independent material clocks see the source transfer measured by the cap?"""

import math

import numpy as np

from spectral_cap import COINCIDENCE, EDGE, EPS, PRIOR, TANGENT, UNIT, joint
from scipy.spatial.transform import Rotation

from workspace import result
from model.candidate_laws.mamenas_visser import candidate as mv

SEED = 190127034
CAL_SIZE = 2**28
HELD_SIZE = 2**29


def instrument(sector, rng):
    lo = 3 * sector
    block = mv.seam_kraus(EDGE, math.sqrt(2))[sector][lo : lo + 3, lo : lo + 3]
    rot = Rotation.from_matrix(block.real).as_rotvec()
    gamma = np.linalg.norm(rot)
    _, modes = np.linalg.eigh(1j * mv.hat(rot / gamma))
    # Outer lines differ by 2 gamma. This disjoint material never sets the booking.
    initial = (modes[:, 0] + modes[:, 2]) / math.sqrt(2)
    # Select the physical quadrature with positive initial-to-active click change.
    effect = (modes[:, 0] - 1j * modes[:, 2]) / math.sqrt(2)
    probs = np.array(
        [abs(np.vdot(effect, state)) ** 2 for state in (initial, block @ initial)]
    )
    calibration = rng.binomial(CAL_SIZE, probs)
    read = calibration / CAL_SIZE
    width = UNIT / math.sqrt(CAL_SIZE)
    contrast = read[1] - read[0]
    contrast_range = np.array([contrast - 2 * width, contrast + 2 * width])
    assert contrast_range[0] > 0
    banks = []
    for s in (-1, 1):
        canonical = joint(rng, PRIOR + s * EPS * TANGENT, 1, HELD_SIZE)
        word = canonical.sum(axis=0)
        hits = rng.binomial(word, probs)
        banks.append(dict(bookings=word.tolist(), clicks_by_booking=hits.tolist()))
    # The estimator uses only the clock's total clicks after the source acts
    # and the independently measured response of this hand to an active booking.
    delta = (
        sum(banks[1]["clicks_by_booking"]) - sum(banks[0]["clicks_by_booking"])
    ) / (2 * EPS * HELD_SIZE)
    sampling = UNIT / (EPS * math.sqrt(HELD_SIZE))
    point = delta / contrast
    interval = [
        (delta - sampling) / contrast_range[1],
        (delta + sampling) / contrast_range[0],
    ]
    assert interval[0] < 0.5 < interval[1] and interval[0] > 0
    return dict(
        sector=sector,
        outer_phase_step=2 * gamma,
        calibration_samples=CAL_SIZE,
        quiet_active_calibration_hits=calibration.tolist(),
        held_samples=HELD_SIZE,
        held_arms=banks,
        inferred_booking_slope=point,
        simultaneous_99=interval,
        sparse_dense_counterfactual_clock_click_difference_on_paired_words=0,
    )


def run():
    rng = np.random.default_rng(SEED)
    baseline_activation = float(PRIOR @ ((1 - COINCIDENCE) / 2))
    return dict(
        seed=SEED,
        baseline_active_probability=baseline_activation,
        prior_source_transfer=EPS,
        exact_booking_rate_slope=float(TANGENT @ ((1 - COINCIDENCE) / 2)),
        clocks=[instrument(s, rng) for s in (0, 1)],
    )


if __name__ == "__main__":
    result("row19_overlap/cap-clocks", run())
