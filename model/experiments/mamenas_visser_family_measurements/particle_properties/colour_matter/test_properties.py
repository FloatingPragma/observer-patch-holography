import json
import numpy as np

from . import __main__ as m


def test_measured_charges_with_one_fixed_pointer_and_two_backgrounds():
    doc = json.loads((m.HERE / "results.json").read_text())
    for lab in doc["labs"]:
        for name, row in lab["cohorts"].items():
            material = row["material"]
            anti = row["complemented"]
            count = len(material["word"])
            q = material["word"].count("1") - count / 3
            for x, value in [
                (material["charge_one_mark"], q),
                (anti["charge_one_mark"], count / 3 - q),
                (anti["charge_two_mark"], -q),
            ]:
                assert x["interval"][0] < value < x["interval"][1]
            for cohort in (material, anti):
                assert cohort["native_five_turn_dark"]["hits"] == 0
                assert cohort["exchange"]["CAR_dark"]["hits"] == m.meter.SHOTS
                assert cohort["exchange"]["address_swap_dark"]["hits"] == 0
                col = cohort["colour"]
                if "triple" in name:
                    assert col["coherent common SU3"]["determinant"][0] > 0.9950
                    assert col["one conjugated leg"]["determinant"][1] < 0.106
                else:
                    a, b = (
                        col["fundamental_plate"]["interval"],
                        col["conjugate_plate"]["interval"],
                    )
                    assert b[1] < 0 < a[0]
            if "triple" in name:
                work = row["work_positive_controls"]
                assert work["uncoupled"]["coincidence_grid_lines"] == []
                assert work["equal"]["coincidence_grid_lines"] == [8]
                assert work["split"]["coincidence_grid_lines"] == [
                    8 if name == "neutral triple" else 11
                ]
    atlas = json.loads((m.HERE / "atlas.json").read_text())
    assert set(atlas) == set("udsctb") | {"proton", "neutron"}
    assert all(
        set(row) == set(("charge", "spin", "colour", "mass", "remaining"))
        for row in atlas.values()
    )


def test_su3_versus_native_and_full_register_exchange():
    D = m.source.measure.DET.reshape((3,) * 3)
    phi = np.diag(np.exp(1j * np.array([0.8, -0.8, 0])))
    np.testing.assert_allclose(m.overlap(D, [phi] * 3), 1)
    np.testing.assert_allclose(
        abs(m.overlap(D, [phi, phi, phi.conj()])) ** 2,
        abs(np.trace(phi @ phi) / 3) ** 2,
    )
    for real in m.loop():
        np.testing.assert_allclose(
            np.linalg.matrix_power(real, 5), np.eye(3), atol=1e-13
        )
        np.testing.assert_allclose(m.overlap(D, [real] * 3), 1, atol=1e-13)
