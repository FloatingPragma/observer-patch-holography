import json
import numpy as np

from . import __main__ as m


def test_encoded_flight_and_weak_chirality_on_actual_modes():
    excerpt = json.loads(m.sphere.EXCERPT.read_bytes())
    for port in (4, 10):
        C, g, fired, _ = m.material(excerpt, port)
        assert len(fired) == 2
        for w in (-8, -5, 0, 5, 8):
            z, v = m.flight(C, w)
            wave = (
                np.exp(2j * np.pi * w * np.arange(m.SIZE) / m.SIZE)[:, None]
                * v[None, :]
                / np.sqrt(m.SIZE)
            )
            initial = wave.copy()
            wave = wave @ C.T
            for _ in range(2):
                wave = np.roll(wave @ (m.EYE + m.X) / 2, 1, axis=0) + np.roll(
                    wave @ (m.EYE - m.X) / 2, -1, axis=0
                )
            wave = wave @ C.T
            np.testing.assert_allclose(np.vdot(initial, wave), z, atol=1e-13)
            for tag, sign in (("minus", -1), ("plus", 1)):
                L, R, N = m.SLOTS[tag]
                ev = m.lift_state(v, sign == 1)
                assert m.TABLE[L]["Q"] == m.TABLE[R]["Q"] == sign
                assert m.TABLE[N]["Q"] == 0
                np.testing.assert_allclose(
                    abs(ev[L]) ** 2, m.active_probability(g, w, sign == 1), atol=1e-13
                )
                np.testing.assert_allclose(np.vdot(ev, ev), 1)


def test_all_held_readings_and_countermodels():
    ds = json.loads((m.HERE / "results.json").read_text())
    for lab in (0, 1):
        rows = [v["labs"][lab] for v in ds["ports"].values()]
        assert rows[0]["gap_interval"][1] < rows[1]["gap_interval"][0]
        for a in rows:
            assert a["clock_and_ruler"]["massless_pulse_arrivals"][2] == m.SHOTS
            assert sum(a["clock_and_ruler"]["published_prefix"]) == 2
            assert a["spatial_rotation"]["whole_native_vector_dark"]["hits"] == 0
            assert a["spatial_rotation"]["supplied_spinor_lift_dark"]["hits"] == m.SHOTS
            for tag, r in a["signs"].items():
                target = 1 if tag == "plus" else -1
                assert r["charge"]["interval"][0] < target < r["charge"]["interval"][1]
                assert (
                    r["neutral_partner"]["interval"][0]
                    < 0
                    < r["neutral_partner"]["interval"][1]
                )
                assert r["exchange"]["odd_CAR_dark"]["hits"] == m.SHOTS
                assert r["exchange"]["even_exchange_dark"]["hits"] == 0
                for h in r["held_windings"].values():
                    pi = h["prediction_from_recoil"]
                    ci = h["conversion"]["interval"]
                    assert max(pi[0], ci[0]) <= min(pi[1], ci[1])
                    arr = np.asarray(
                        h["conversion"]["charged_neutral_by_pointer_minus_zero_plus"]
                    )
                    assert (
                        arr.sum() == m.SHOTS
                        and arr[1, 1 + target] == h["conversion"]["hits"]
                    )
