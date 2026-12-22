import json
from itertools import product

import numpy as np
from scipy.linalg import expm

from . import __main__ as w


def test_measured_neutral_implication_and_distinct_pole_ensembles():
    g, y = 0.43, 0.17
    for arm in w.ARMS:
        _, channels, currents = w.setup(arm, g, y)
        a = np.sqrt(2) if arm.startswith("endpoint_") else 1
        b = np.sqrt(2) if arm == "endpoint_everywhere" else 1
        expected = (a - b) * g * y / (2 * np.hypot(g, a * y))
        J = np.einsum("i,ijk->jk", channels["photon+"][0], currents)
        np.testing.assert_allclose(J[0, 0], expected, atol=1e-14)
        np.testing.assert_allclose(
            w.matter.absorption(channels["photon+"][0], currents)[0, 0],
            np.sin(expected),
            atol=1e-14,
        )
    A, _, _ = w.setup("endpoint_poles", g, y)
    B, _, _ = w.setup("endpoint_everywhere", g, y)
    np.testing.assert_array_equal(A, B)


def test_time_filtered_two_vertex_matched_to_full_gate_ancilla_evolution():
    mass, channels, currents = w.setup("ordinary", 0.438, 0.167)
    for field, k in product(("Z", "W+", "photon+"), (0, 2)):
        H, vals, basis = w.field_spectrum(mass, k)
        v = channels[field][0]
        x = w.source_vector(H, v, False)
        select = (0, 1) if field == "W+" else (0, 0)
        amp = w.matter.absorption(v, currents)[select]
        direct = [np.vdot(amp * x, expm(-1j * H * t) @ (amp * x)) for t in (0, 7, 32)]
        spectrum = abs(amp) ** 2 * w.return_at_stops(
            (H, vals, basis), v, np.array([0, 7, 32])
        )
        np.testing.assert_allclose(direct, spectrum, atol=2e-13)
    assert 0 < 1 - sum(w.WEIGHTS) < 1e-5


def test_held_records_close_the_clock_identity_and_capture_all_original_starts():
    record = json.loads((w.HERE / "results.json").read_bytes())
    for lab, hists in zip(record["labs"], record["counts"], strict=True):
        for arm in w.ARMS:
            q = lab[arm]
            expected_rho = 1.25**2 if arm == "charged_only_high" else 1
            if arm == "endpoint_poles":
                assert q["rho"][1] < 0.89 and q["vertices"]["photonNu"][0] > 0.029
            else:
                assert q["rho"][0] <= expected_rho <= q["rho"][1]
                assert q["vertices"]["photonNu"][0] <= 0 <= q["vertices"]["photonNu"][1]
            assert all(b["agrees"] for b in q["two_vertex"].values())
            assert all(sum(c) == w.STARTS for c in hists[arm]["two_vertex"].values())
            assert all(sum(c) == w.STARTS for c in hists[arm]["current"].values())
            for times in hists[arm]["pole"].values():
                assert all(
                    sum(counts) == w.STARTS for pairs in times for counts in pairs
                )
