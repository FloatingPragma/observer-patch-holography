"""Apply retained native SWAP comparisons to an arrived clear stock and a bypass label."""

from math import sqrt

import numpy as np

from ...observer_metrology.mediated_exchange import instrument
from ...row_11.large_slice.retained_current import ray_frame, returned_comparison, self_bank_ready_probability


def cartan_grant(hand):
    """Three selective comparisons give diag(z,z,conj(z)^2) on just the labelled arm."""
    axial, circular, turn, z = hand
    inverse_double = (axial, circular.conj(), turn @ turn, z.conjugate()**2)
    np.testing.assert_allclose(inverse_double[2] @ inverse_double[1],
                               inverse_double[3] * inverse_double[1], atol=2e-13)
    axes = np.eye(3)
    grant = np.eye(9, dtype=complex)
    for i, phase_hand in enumerate((hand, hand, inverse_double)):
        k, _ = returned_comparison([ray_frame(axes[i]), axes], phase_hand)
        grant = k @ grant
    probability = 17.0**-6
    np.testing.assert_allclose(grant.conj().T @ grant / probability, np.eye(9), atol=1e-12)
    conditional = grant / sqrt(probability)
    cartan = np.diag([z, z, z.conjugate()**2])
    np.testing.assert_allclose(np.linalg.det(cartan), 1, atol=5e-14)
    expected = np.eye(9, dtype=complex)
    expected[::3, ::3] = cartan
    np.testing.assert_allclose(conditional, expected, atol=1e-12)
    return conditional, cartan


def ramsey(stock, grant):
    """Select the label in the two indicated quadratures, summing over returned material."""
    x, y = np.eye(3)[:2]
    after = (grant @ np.kron(stock, (x+y) / sqrt(2))).reshape(3, 3)
    return np.array([np.linalg.norm(after @ analyzer.conj())**2
                     for analyzer in ((x+y) / sqrt(2), (x+1j*y) / sqrt(2))])


def native_grid_hand():
    """A fixed allowed single-minus booking repeated 22 times on the rotation hand."""
    unitary = instrument.rotation(sqrt(1/2))
    eigenvalues, vectors = np.linalg.eig(unitary)
    a = vectors[:, np.argmin(abs(eigenvalues - 1))]
    b = vectors[:, np.argmax(np.angle(eigenvalues))]
    turn = np.linalg.matrix_power(unitary, 22)
    return a, b, turn, np.vdot(b, turn @ b)


def run(arrived):
    blank = np.eye(3)[0]
    inputs = {"original_receiver": arrived, "fresh_blank": blank}
    starts = 2**56
    # Two ready self banks plus an accepted two-data return at each of three calls.
    pass_prob = (self_bank_ready_probability()**2 / 17**2)**3
    np.testing.assert_allclose(pass_prob, 1 / 23409**3, atol=0, rtol=2e-15)
    labs = []
    for calibration_seed, cohort_seed in ((507341, 507347), (507349, 507359)):
        measured, forward = instrument.commission(9/4, 2*np.pi/3,
            np.random.default_rng(calibration_seed), flip=True, visits=3)
        a, b, turn, z = forward
        reverse = (a, b.conj(), turn, z.conj())
        parked = (a, b, np.eye(3), 1+0j)
        rng = np.random.default_rng(cohort_seed)
        lab = {"hand_calibration_seed": calibration_seed, "cohort_seed": cohort_seed,
               "minus_AA_BB_AB": measured["minus_AA_BB_AB"],
               "measured_hand_contrast": round(float(measured["observed_s"]), 10),
               "relative_hand_radians": round(float(measured["circular_phase"]), 10), "arms": {}}
        for name, hand in (("commissioned", forward), ("opposite_hand", reverse), ("parked", parked)):
            op, cartan = cartan_grant(hand)
            response = {}
            for source, ray in inputs.items():
                prediction = ramsey(ray, op)
                phi = np.vdot(ray, cartan @ ray)
                np.testing.assert_allclose(prediction, [(1+phi.real)/2, (1-phi.imag)/2], atol=2e-13)
                # The original source is real; also check a complex test vector and
                # its conjugate below so this phase-blindness is not vacuous.
                grants = int(rng.binomial(starts, pass_prob))
                yes = int(rng.binomial(grants, float(prediction[1])))
                response[source] = {"conditional_cosine_and_quadrature": np.round(prediction, 9).tolist(),
                                    "accepted": grants, "quadrature_yes": yes,
                                    "quadrature_no": grants - yes, "other_starts": starts - grants}
            lab["arms"][name] = response
            v = np.array([1, 2j, -1j]) / sqrt(6)
            np.testing.assert_allclose(ramsey(v, op), ramsey(v.conj(), op), atol=2e-13)
        labs.append(lab)
    discrete = native_grid_hand()
    op, _ = cartan_grant(discrete)
    return {
        "protocol": "Intervention immediately after the native receiving port's last external turn, with a fresh coherent bypass label. Three accepted physical comparisons with Cartesian material axes carry hand phases +a,+a,-2a. Conditional on the commissioned hand settings and the supplied auxiliary preparation.",
        "example_receiver_polarization_probabilities": np.round(abs(arrived)**2, 9).tolist(),
        "starts_per_lab_per_source_and_hand": starts,
        "all_three_returns_probability_per_start_given_hand_settings": "1 / 23409^3",
        "cohorts": "Seeded binomial laboratory counts sampled from the exact finite probabilities; intermediate offered starts analytically marginalized.",
        "continuous_law_hand_labs": labs,
        "eight_shot_grid_control": {
            "setting": "One minus out of eight, repeated 22 times on seam (2,3); each phase comparison conditions on the indicated hand settings.",
            "positive_hand_radians_mod_2pi": round(float(np.angle(discrete[-1])), 9),
            "maximum_residual_from_exact_centre_over_input_rays": round(float(max(
                abs(discrete[-1]-np.exp(2j*np.pi/3)),
                abs(discrete[-1].conjugate()**2-np.exp(2j*np.pi/3)))), 9),
            "original_receiver_cosine_and_quadrature": np.round(ramsey(arrived, op), 9).tolist(),
            "fresh_blank_cosine_and_quadrature": np.round(ramsey(blank, op), 9).tolist(),
        },
        "incoherent_reference_arm_quadrature": 0.5,
        "interpretation": "The commissioned near-centre interferometer couples to the native receiving triplet. A fresh blank triplet gives the same centre fringe in the exact-centre limit. On a fixed native crossing sign the peer still carries its local rotated stock. No source-generated colour action on an emitted and reabsorbed carrier has been isolated.",
    }
