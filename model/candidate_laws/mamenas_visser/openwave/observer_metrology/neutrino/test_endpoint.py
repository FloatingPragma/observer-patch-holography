import itertools
import json

import numpy as np
import pytest
from model.experiments.mamenas_visser import defect_field as field
from model.experiments.replay_comparison import check_replay

from . import __main__ as study


def contains(record, value):
    return record[1] <= value <= record[2]


def test_cubic_energy_counts_direct_fourier_eigenphases_and_charge_side_isometry():
    old = json.loads(study.flight.RECEIPT.read_bytes())
    for key in ("P5", "P4", "P6"):
        phi = old["labs"][0]["bookings"][key]["published_phi"]
        coin, _ = study.coin_at(float(np.sqrt(phi)), 0)
        m = float(np.max(np.angle(np.linalg.eigvals(coin))) / study.DT)
        for idx in ((0, 0, 0), (1, 0, 0), (-7, 4, 6), (32, 32, 32), (10, -13, 27)):
            U = field.fourier_step(
                study.SIZE, idx, coin, routed=True, reverse_order=True
            ) @ field.fourier_step(study.SIZE, idx, coin, routed=True)
            theta = (
                2
                * study.DT
                * study.energy(
                    m, np.prod(np.cos(4 * np.pi * np.array(idx) / study.SIZE))
                )
            )
            np.testing.assert_allclose(
                sorted(np.angle(np.linalg.eigvals(U))),
                [-theta, -theta, theta, theta],
                atol=1e-12,
            )
    U = study.tag_basis()
    # Each mass lot has an orthogonal escaping neutral, so the charged-side pass is a mixture.
    amplitudes = U[:, 0]
    joint = np.diag(amplitudes)
    np.testing.assert_allclose(
        joint @ joint.conj().T, np.diag(abs(amplitudes) ** 2), atol=1e-12
    )
    assert study.cube()[1].sum() == pytest.approx(1)


def test_positional_multiplicities_and_threshold_calibration():
    for row in ((0, 0, 0), (0, 0, 1), (1, 2, 3), (0, 2, 2)):
        classes = {
            tuple(val * sign for val, sign in zip(v, bits, strict=True))
            for v in itertools.permutations(row)
            for bits in itertools.product((-1, 1), repeat=3)
        }
        multi = (
            6
            // np.prod([study.factorial(row.count(i)) for i in set(row)])
            * 2 ** sum(x != 0 for x in row)
        )
        assert len(classes) == multi
    for mass in (0.51, 1.07, 1.41):
        for cut in study.WINDOWS:
            p = sum(mass <= cut + delta + 1e-12 for delta in study.OFFSETS) / len(
                study.OFFSETS
            )
            assert p == pytest.approx(study.pass_probability(mass, cut, False))


def test_detector_banks_replay_and_external_comparisons():
    record = json.loads((study.HERE / "results.json").read_bytes())
    check_replay(study.run(), record)
    for station in record["labs"]:
        lo, hi = [
            station["programs"][name]["analysis"]["squared_offset_chart"]
            for name in ("low", "shifted")
        ]
        assert contains(lo, 0.25) and contains(hi, 1.25) and hi[1] - lo[2] > 0.92
        for program in station["programs"].values():
            a = program["analysis"]
            for flavour in a["flavours"].values():
                for row in flavour["windows"].values():
                    assert contains(row["flight_prediction"], row["observed"][0])
                    assert contains(row["observed"], row["flight_prediction"][0])
                    assert contains(row["endpoint_prediction"], row["observed"][0])
                assert flavour["endpoint_mbeta_eV"][2] < study.BOUND_EV
            banks = program["endpoint_passes"]
            for t in study.TAG_NAMES:
                assert all(n == 0 for n in banks["vertex_cut"][t].values())
                assert banks["onsite_only"][t]["2.05"] == study.SHOTS
        lower = station["programs"]["low"]["analysis"]["flavours"]["A"][
            "endpoint_mbeta_eV"
        ]
        raised = station["programs"]["shifted"]["analysis"]["flavours"]["A"][
            "endpoint_mbeta_eV"
        ]
        assert lower[2] < raised[1]


def test_heavy_neutral_content_from_charged_tags_without_near_detector_input():
    data = json.loads((study.HERE / "results.json").read_bytes())
    U = study.tag_basis()
    for station in data["labs"]:
        m = station["independent_mixing_meter"]
        for i, t in enumerate(study.TAG_NAMES):
            row = m["inferences"][t]
            for v, wt in zip(row["weights"], abs(U[:, i]) ** 2, strict=True):
                assert contains(v, wt)
            assert (
                row["weights"][2][1]
                > m["Daya_Bay_electron_third_weight_central_and_three_quoted_errors"][2]
            )
            assert contains(row["held_1p90_prediction"], row["held_1p90_reading"][0])
