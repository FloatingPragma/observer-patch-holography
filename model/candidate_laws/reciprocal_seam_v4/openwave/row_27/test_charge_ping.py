"""Check the timing and normalizations without adaptive communication."""

from itertools import product
import json
from math import pi

import numpy as np

from . import charge_ping as ping


def all_words(a, b, rho):
    """Read every appointed bit even on failure, then sort the transcripts."""
    out = np.zeros(8)
    # At 2,4,6,8 ask FAR. At 5,7,9 ask HOME. Odd reverse start is separate.
    stops = {2: 2, 4: 2, 5: 0, 6: 2, 7: 0, 8: 2, 9: 0}
    for bits in product((0, 1), repeat=len(stops)):
        tape = dict(zip(stops, bits, strict=True))
        op = np.eye(3)
        for t in range(1, 10):
            op = (a if t % 2 else b) @ op
            if t in tape:
                op[(np.arange(3) == stops[t]) != tape[t]] = 0
        mass = (op @ rho @ op.conj().T).trace().real
        index = 0
        if tape[2]:
            index = 7
            for j in range(3):
                if not tape[4 + 2 * j]:
                    index = 2 + 2 * j - tape[5 + 2 * j]
                    break
                assert not tape[5 + 2 * j] or abs(mass) < 1e-13
        out[index] += mass
    return out


def test_joint_record_and_local_prediction():
    data = ping.report()
    saved = json.loads(ping.OUT.read_bytes())
    assert saved["manifest"] == data["manifest"]
    assert saved["far_depart"] == data["far_depart"] == [4, 6, 8]
    assert saved["home_return"] == data["home_return"] == [5, 7, 9]
    for panel, record in zip(data["panels"], saved["panels"], strict=True):
        assert panel["names"] == record["names"] == [1370901768, 1370899716, 1370899719]
        field = panel["field"]
        assert field == record["field"]
        _, (a, b) = ping.source.guide(field)
        g = pi / 4
        p = panel["hop"]
        assert 0.4996 < p < 0.5 and abs(record["hop"] - p) < 1e-12
        for i, case in enumerate(panel["cases"]):
            rho = ping.source.launches(b @ a)[i // 2]
            if i % 2:
                rho = (a @ rho @ a.conj().T)[::-1, ::-1]
            price = -2 * g * rho[0, 1].real
            assert abs(case["price"] - price) < 1e-12
            off, on = case["off"], case["on"]
            for turn, label in enumerate(("off", "on")):
                start = rho.copy()
                if turn:
                    start[1:, 0] = 0
                    start[0, 1:] = 0
                words = all_words(a, b, start)
                assert abs(sum(words) - 1) < 1e-12
                np.testing.assert_allclose(
                    words, case[label]["words"], atol=1e-12, rtol=0
                )
                for key, value in case[label].items():
                    np.testing.assert_allclose(
                        value, record["cases"][i][label][key], atol=1e-12, rtol=0
                    )
                assert abs(sum(words[1:3]) / (1 - words[0]) - p) < 1e-12
            np.testing.assert_allclose(
                np.array(off["words"][1:]) / off["far2"],
                np.array(on["words"][1:]) / on["far2"],
                atol=1e-12,
                rtol=0,
            )
            for key in (
                "price",
                "repeat",
                "predicted_local",
                "predicted_far",
                "predicted_back",
            ):
                np.testing.assert_allclose(
                    case[key], record["cases"][i][key], atol=1e-12, rtol=0
                )
            assert abs(on["far1"] - off["far1"]) < 1e-12
            local = on["home3"] - off["home3"]
            far = on["far2"] - off["far2"]
            false = on["early3"] - off["early3"] - local
            assert abs(local - case["predicted_local"]) < 1e-12
            assert abs(far - case["predicted_far"]) < 1e-12
            assert abs(false + (1 - p) * far) < 1e-12
            diff = np.subtract(on["words"], off["words"])[1:7:2]
            np.testing.assert_allclose(diff, case["predicted_back"], rtol=0, atol=1e-12)
            assert np.sign(false) == np.sign(price) == -np.sign(diff[0])
            assert abs(false) > 0.0307 and abs(diff[-1]) > 0.0038


def test_source_erasure_and_unbalanced_control():
    for field in (-1, 0):
        _, (a, b) = ping.source.guide(field)
        # Full position at launch, then discard, instead of the binary sender.
        plus, minus = ping.source.launches(b @ a)
        for state in (
            np.diag(np.diag(plus)),
            np.diag(np.diag(minus)),
            (plus + minus) / 2,
        ):
            off, on = [ping.replies(state, a, b, t) for t in (False, True)]
            np.testing.assert_allclose(on["words"], off["words"], atol=1e-13)
        # Steady but not uniform. The uniform contrast law must not be reused.
        state = np.linalg.eigh(b @ a + (b @ a).conj().T)[1][:, 0]
        rho = np.outer(state, state.conj())
        np.testing.assert_allclose(ping.move(b @ a, rho), rho, atol=1e-13)
        off, on = [ping.replies(rho, a, b, t) for t in (False, True)]
        assert (
            abs(
                on["home3"]
                - off["home3"]
                + abs(a[1, 0]) ** 2 * (on["far2"] - off["far2"])
            )
            > 0.01
        )
