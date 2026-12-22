import json

import numpy as np
from scipy.spatial.transform import Rotation

from . import __main__ as run
from . import relay


def test_real_twofold_filter_and_shared_trace_contraction():
    positive, negative = relay.menus(relay.halfturns())
    assert len(positive) == len(negative) == 15
    for p, q in zip(positive, negative, strict=True):
        np.testing.assert_allclose(p + q, relay.I9, atol=2e-14)
        np.testing.assert_allclose(p @ p, p, atol=2e-14)
    filters = relay.effects(positive, 32)
    psi = np.array([1, 2j, -1j]) / np.sqrt(6)
    rho = np.outer(psi, psi.conj())
    for n in (0, 1, 2, 4, 8, 16, 32):
        t = (3 / 5) ** n
        np.testing.assert_allclose(filters[n], relay.TRACE + t * relay.FIVE, atol=3e-13)
        predicted = (1 - t) * rho / 9 + t * (relay.EYE + rho.T) / 6
        actual = relay.remote(filters[n], rho, relay.TRACE)
        np.testing.assert_allclose(actual, predicted, atol=3e-13)
        assert np.isclose(actual.trace(), (1 + 5 * t) / 9)
    np.testing.assert_allclose(
        relay.remote(relay.TRACE, rho, relay.TRACE), rho / 9, atol=2e-14
    )


def test_gateway_pulses_hit_local_b_and_analysis_preserves_remote_marginal():
    # Noninvolutive calibration error makes the tensor-factor choice detectable.
    rotation = Rotation.from_rotvec([0.7, -0.3, 0.2]).as_matrix()
    plus, minus = relay.menus([rotation])
    pair, fail = relay.prepare_pair(plus, minus, 1)
    local = np.kron(rotation, relay.EYE)
    expected = local @ relay.SYM @ local @ relay.SYM
    np.testing.assert_allclose(pair, expected @ expected.T / 9, atol=2e-14)
    collocated_at_c = relay.SWAP @ pair @ relay.SWAP
    assert np.linalg.norm(pair - collocated_at_c) > 0.05
    assert np.isclose(np.trace(pair) + sum(np.trace(r) for r in fail), 1)
    psi = np.array([1, 0, 1j]) / np.sqrt(2)
    effects = relay.effects(plus, 3)
    for auxiliary in (False, True):
        outcomes = relay.admissions(
            effects, np.outer(psi, psi.conj()), pair, sacrificial=auxiliary
        )
        np.testing.assert_allclose(sum(outcomes), relay.marginal(pair), atol=2e-13)
        assert min(np.linalg.eigvalsh(x).min() for x in outcomes) > -1e-12


def test_original_denominators_and_public_message_witness():
    result = json.loads((run.HERE / "results.json").read_bytes())
    for lab in result["labs"]:
        arms = lab["settings"]
        for name, row in arms.items():
            h = np.array(list(row["tag_x_first_refusal_then_pass_x_far_tag"].values()))
            assert h.shape[:2] == (2, 3)
            assert h.shape[-1] == 3 and np.all(h >= 0)
            assert np.all(h.sum(axis=(2, 3)) == run.SHOTS)
            if name == "product_gateway_64":
                assert h.shape[2] == 131
            assert row["inference"]["withheld_message_tag_variation_upper"] < 0.003
        full = arms["product_gateway_64"]["inference"]
        assert full["conditional_process_fidelity_lower"] > 0.998
        assert full["unnormalized_classical_excess_lower"] > 0.007
        assert 0.012 < full["both_basis_success_lower"] < 0.013
        assert (
            lab["resource_calibration"]["64"]["conditional_trace_fidelity_lower"]
            > 0.999
        )
        assert arms["exact_trace"]["inference"]["both_basis_success_lower"] > 0.1
        assert (
            arms["incident_64"]["inference"]["conditional_process_fidelity_lower"]
            > 0.999
        )
        assert (
            arms["product_gateway_16"]["inference"][
                "conditional_process_fidelity_lower"
            ]
            > 0.60
        )
        for name in (
            "native_booking",
            "sacrificial_filter",
            "dephased_resource",
            "independent_resource",
            "single_axis_16",
        ):
            assert arms[name]["inference"]["unnormalized_classical_excess_lower"] < 0
        classical = arms["dephased_resource"]["inference"]["basis"]
        assert classical["Z"]["conditional_correct"] > 0.99
        assert abs(classical["X"]["conditional_correct"] - 1 / 3) < 0.002


def test_signed_daughter_uses_the_same_heralded_remote_launch():
    result = json.loads((run.HERE / "results.json").read_bytes())
    for lab in result["labs"]:
        for key in ("native_booking", "sacrificial_filter", "product_gateway_64"):
            arms = lab["settings"][key]["daughter_counts"]
            signed = []
            for i in range(3):
                pulse = np.array(arms[str(i)]["pulse"])
                off = np.array(arms[str(i)]["off"])
                assert pulse.sum() == off.sum() == run.SHOTS
                assert not np.any(pulse[:, 3:6]) and not np.any(off[:, :6])
                signed.append(pulse[-1, :3] / pulse[-1].sum())
            response = np.array(signed)
            if key == "product_gateway_64":
                assert np.all(
                    (response.diagonal() > 0.49) & (response.diagonal() < 0.51)
                )
                assert np.max(response - np.diag(response.diagonal())) < 0.001
            else:
                assert np.max(abs(response - 1 / 6)) < 0.003
