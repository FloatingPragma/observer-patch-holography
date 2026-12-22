import json

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser import candidate as mv
from model.experiments.mamenas_visser_family_measurements.scalar_boson import (
    __main__ as assay,
)
from model.experiments.replay_comparison import check_replay



@pytest.fixture(scope="module")
def receipt():
    return json.loads(assay.FILE.read_text())


def test_isotropic_seam_profile_for_many_bookings():
    for case in ("isotropic_pure", "isotropic_sector", "isotropic_off"):
        ports = assay.initial(case)
        expected = [mv.mismatch(ports[a], ports[b]) for a, b in mv.LABELLING]
        for j, edge in enumerate((*mv.LABELLING, *reversed(mv.LABELLING))):
            assay.advance(ports, edge, 2 * ((11 * j) % 19) / 19, 0.0)
        np.testing.assert_allclose(
            [mv.mismatch(ports[a], ports[b]) for a, b in mv.LABELLING],
            expected,
            atol=2e-13,
            rtol=0,
        )


def test_exchange_marginals_from_full_instrument():
    rng = np.random.default_rng(426)
    vector = rng.normal(size=36) + 1j * rng.normal(size=36)
    vector /= np.linalg.norm(vector)
    rho = np.outer(vector, vector.conj())
    for exchange in (0.0, 0.5, 1.0):
        ports = list(mv.marginals(rho))
        phi = 0.63
        assay.advance(ports, (0, 1), phi, exchange)
        output = mv.exchange_control(mv.seam_kraus((0, 1), np.sqrt(phi)), rho, exchange)
        np.testing.assert_allclose(ports, mv.marginals(output), rtol=0, atol=2e-14)


def test_pulse_and_matched_controls(receipt):
    for lab in receipt["labs"]:
        path = lab["path"]
        arms = path["arms"]
        plus = assay.initial("aligned_plus")
        minus = assay.initial("aligned_minus")
        off = assay.initial("aligned_off")
        for t, edge in enumerate(assay.PATH):
            a, b = edge
            for s in (plus, minus):
                assert mv.probability(s[a], s[a]) == pytest.approx(1)
                assert mv.probability(s[b], s[b]) == pytest.approx(1)
            assert mv.probability(plus[a], plus[b]) == pytest.approx(
                mv.probability(minus[a], minus[b])
            )
            settings = arms["aligned_plus"]["bookings"]
            for p in (plus, minus, off):
                assay.advance(p, edge, settings[t]["phi"], 0.0)
        for p in (minus, off):
            np.testing.assert_allclose(p[8], plus[8], rtol=0, atol=2e-13)
        real = mv.mismatch(plus[8], plus[9])
        assert 0.17 < real < 0.23
        for case, expectation in (
            ("aligned_adaptive", real),
            ("isotropic_native", 0.0),
            ("aligned_matched_tape", 0.0),
            ("aligned_reversed_pulse", 0.0),
            ("isotropic_half_exchange", 1 / 24),
        ):
            low, high = path["paired_contrasts"][case][2]["far"]["interval"]
            assert low <= expectation <= high
            if expectation:
                assert low > 0
        for name in (
            "isotropic_pure",
            "isotropic_sector",
            "aligned_plus",
            "aligned_minus_coupled",
        ):
            low, high = arms[name]["scalar_records"][0]["source"]["interval"]
            assert low <= 2 / 3 <= high


def test_matched_cost_and_held_spectral_predictions(receipt):
    for lab in receipt["labs"]:
        data = lab["spectroscopy"]
        for t, n in lab["clock"]["opportunities_at_stops"].items():
            assert sum(lab["clock"]["bits"][:n]) == int(t)
        phi = data["booked_setting"]["phi"]
        rotation = mv.seam_unitary(mv.cell_seam_terms((0, 1)), np.sqrt(phi))[:3, :3]
        angle = np.arccos((np.trace(rotation).real - 1) / 2)
        for name, lot in data["readouts"].items():
            for (a, b), r in zip(
                receipt["cell_seams"],
                lot["launch_profile_in_cell_seam_order"],
                strict=True,
            ):
                target = 2 / 3 if len({a, b} & {0, 5}) == 1 else 0.0
                assert r["interval"][0] <= target <= r["interval"][1]
            low, high = lot["last_serviced_seam"]["interval"]
            assert low <= 2 / 3 <= high
            if name == "stationary":
                assert all(row["interval"][0] == 0 for row in lot["records"].values())
                continue
            frequency = angle if name == "axial_circular" else 2 * angle
            fit = lot["short_time_fit"]
            low, high = fit["interval"]
            assert low <= frequency <= high
            for t, forecast in fit["held"].items():
                assert forecast["overlap"]
                held = 1 - np.cos(int(t) * frequency)
                lo, hi = lot["records"][t]["interval"]
                assert lo <= held <= hi


def test_replay(receipt):
    check_replay(json.loads(json.dumps(assay.run())), receipt)
