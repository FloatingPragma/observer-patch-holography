import json

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_27.quantum_transfer import transfer as meter
from model.candidate_laws.reciprocal_seam.openwave.row_27.quantum_transfer import spectroscopy


def test_displaced_two_port_readout_on_an_independent_number_register():
    # Build translations from the oscillator ladder. The initial coherence
    # between levels 0 and 2 has a nonzero phase and is outside the sender's
    # vacuum/marked/odd catalogue. The component sum is checked separately.
    size = 40
    create = np.diag(np.sqrt(np.arange(1, size, dtype=float)), -1)

    def displacement(z):
        return expm(z * create - z.conjugate() * create.T)

    mark, probe, d = .19 + .27j, .37 - .23j, -.44 + .12j
    move, read = displacement(mark), displacement(probe)
    zero = np.eye(size, dtype=complex)[:, 0]
    arms = [displacement(z) @ zero for z in (d, -d)]
    odd = arms[0] - arms[1]
    trial = np.array([1, 0, 1j, .5] + [0] * (size - 4))

    def fringe(v, active):
        v = (move @ v if active else v) / np.linalg.norm(v)
        return np.vdot(v, read @ v)

    for v in (zero, odd, trial):
        blank, marked = fringe(v, False), fringe(v, True)
        assert abs(blank) > .1
        np.testing.assert_allclose(marked / blank, np.exp(2j * (mark.conjugate() * probe).imag),
                                   atol=1e-13, rtol=0)
    for active, shift in ((False, 0j), (True, mark)):
        for name, result in (("vacuum", fringe(zero, active)), ("odd", fringe(odd, active)),
                             ("route_marked", sum(fringe(v, active) for v in arms) / 2)):
            got = meter.displaced_fringe(np.array([d]), np.array([shift]), np.array([probe]), name)
            np.testing.assert_allclose(got, result, atol=1e-13, rtol=0)


def test_relative_phase_requires_two_visible_fringes_and_supports_the_branch_cut():
    n = 2**35
    real = [[n, n], [n, n//2]]
    opposite = [[n, 0], [n, n//2]]
    blind = [[n, n//2], [n, n//2]]
    assert meter.read_arc(real, blind) is None
    assert meter.read_arc(blind, opposite) is None
    assert meter.read_arc([[0, 0], [n, n]], real) is None
    arc = meter.read_arc(real, opposite)
    assert abs(abs(arc["centre_picorad"] / meter.PICO) - np.pi) <= arc["radius_picorad"] / meter.PICO


def test_same_low_visibility_source_recovers_a_signed_reading_on_one_winding():
    record = json.loads((meter.HERE / "transfer.json").read_bytes())
    mixture = record["low_visibility_source"]
    for panel in mixture["receivers"].values():
        counts = panel["blank_XY"] + panel["marked_XY"]
        for (admitted, yes), (tagged, incident, odd, yes_tagged, yes_odd) in zip(
                counts, panel["source_counts_in_bank_order"], strict=True):
            assert 0 < odd < incident and 0 <= yes_tagged <= tagged and 0 <= yes_odd <= odd
            assert tagged + incident == mixture["launches_per_bank"]
            assert [admitted, yes] == [odd + tagged, yes_tagged + yes_odd]
    original, alternate = (mixture["receivers"][k] for k in ("original_three", "one_winding"))
    assert meter.phase_arc(original) is None
    assert original["blank_visibility_trillionths"][1] < .00022 * meter.PICO
    lo, hi = meter.phase_arc(alternate)
    assert .03 < lo < hi < .032


def test_observed_transfers_include_the_independent_collider_predictions():
    record = json.loads((meter.HERE / "transfer.json").read_bytes())
    collider = json.loads((meter.HERE / "native.json").read_bytes())
    assert record["manifest_sha256"] == collider["manifest_sha256"]
    assert record["wiring_sha256"] == collider["wiring_sha256"]
    for rate, preparations in record["panels"].items():
        predictions = collider["retarded_phase_trillionths"][rate]
        for observations in preparations.values():
            for setting, panel in observations.items():
                route, wait = setting.split("/")
                estimate = predictions[route][wait] / meter.PICO
                probabilities = panel["computed_XY_positive_billionths"]
                blank, marked = (complex(*(2 * p / 10**9 - 1 for p in probabilities[key]))
                                 for key in ("blank", "marked"))
                # Each Cartesian sign is rounded to within 1e-9 in the receipt.
                assert abs(marked - blank * np.exp(1j * estimate)) < 3e-9
                assert panel["phase_arc"] == meter.read_arc(panel["blank_XY"], panel["marked_XY"])
                arc = meter.phase_arc(panel)
                if arc is not None:
                    assert arc[0] <= estimate <= arc[1]
    rescued = record["low_visibility_source"]["receivers"]["one_winding"]
    lower, upper = meter.phase_arc(rescued)
    assert lower < collider["single_receiver_phase_trillionths"]["h1_3"] / meter.PICO < upper


def test_spectral_rank_witness_respects_a_two_frequency_receiver():
    actual = json.loads((meter.HERE / "spectroscopy.json").read_bytes())
    for panel in actual["panels"].values():
        bounds = spectroscopy.signed_minor(panel)
        assert bounds == panel["signed_minor_trillionths_rad_cubed"]
        assert bounds[1] < 0 or 0 < bounds[0]
    time = np.arange(spectroscopy.WAITS)
    two = .12 * np.cos(.521 * time - .37) + .08 * np.sin(.819 * time + .22)
    n = spectroscopy.SHOTS
    control = {"phase_absolute_ceiling_nanorad": spectroscopy.SCALE,
               "parked_X_yes": n, "parked_Y_yes": n // 2,
               "marked_Y_yes": [round(n * (1 + x) / 2) for x in np.sin(two)]}
    lo, hi = spectroscopy.signed_minor(control)
    assert lo <= 0 <= hi
