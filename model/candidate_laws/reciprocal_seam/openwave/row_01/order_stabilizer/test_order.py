import json
import numpy as np
import pytest

from . import measure as m


def source():
    return json.loads((m.HERE / "readings.json").read_text())["source"]


def test_echo_on_arbitrary_weak_direction():
    rng = np.random.default_rng(20261212)
    for _ in range(24):
        x = rng.normal(size=2) + 1j * rng.normal(size=2)
        x = x / np.linalg.norm(x)
        u, _ = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))
        fw = rng.normal(size=2)
        expected = (1 + np.vdot(x, u @ x).real) / 2
        m.close(m.instrument(x, u, fw, -fw), expected)
        m.close(m.instrument(x, u, fw, -fw, marker=True), 0.5)


def test_material_inference_ignores_all_shifts():
    s = source()
    actual = m.measure(s)
    for r in s["trials"]:
        r["birth"]["changeThirds"] = -42
        x = 0.19 if r["birth"]["left"] == 4 else 9.7
        r["away"]["changeThirds"], r["back"]["changeThirds"] = x, -x
    foil = m.measure(s)
    assert actual["herald"] == foil["herald"]
    for h in ("4", "5"):
        assert actual["tilt"][h] == foil["tilt"][h]
        assert max(actual["tilt"]["phase_returns"][h]) < 1
    assert (
        actual["changed_writes"]["registered"] != foil["changed_writes"]["registered"]
    )


def test_reversed_herald_and_pooled_comparison():
    s = source()
    groups, fw, bw = m.branches(s)
    _, _, settings = m.pulses()
    laws = [m.read(groups[h], settings, fw, bw) for h in (4, 5)]
    nulls = m.infer(laws)
    reversed_nulls = m.infer(laws[::-1])
    m.close(nulls[0][1], reversed_nulls[1][1])
    m.close(nulls[0][1] @ m.gram(laws[1]) @ nulls[0][1], 1)
    pooled = m.gram(sum(laws) / 2)
    m.close(np.linalg.eigvalsh(pooled)[-4:], [1, 1, 1, 3])


def test_alias_and_changed_reverse():
    # One link angle could confuse a nonzero response with an exact null.
    x = np.array([1.0, 0.0])
    delta = np.array([2 * np.pi, 0.0])
    p = m.instrument(x, m.I2, delta, -delta, phase=m.ANGLES)
    m.close(p[0], 1.0)
    assert p[1] < 0.1
    s = source()
    s["trials"][0]["back"]["changeThirds"] += 1
    with pytest.raises(ValueError):
        m.branches(s)


def test_probabilities_controlled_independently_of_null_search():
    s = source()
    r = m.measure(s)
    for k, v in r["changed_writes"].items():
        for h, shift in zip(("5", "4"), v["outward"], strict=True):
            np.testing.assert_allclose(
                v["phase_returns"][h],
                np.cos(m.ANGLES * shift / 2) ** 2,
                atol=6e-12,
                rtol=0,
                err_msg=k,
            )
    assert r["herald"]["4"]["matrix_real"] != r["tilt"]["4"]["matrix_real"]
