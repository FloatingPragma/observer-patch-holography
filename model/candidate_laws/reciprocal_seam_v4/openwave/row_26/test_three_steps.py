"""Check booked bridges, closed electric writes, first interference and pulse gain."""

from collections import Counter
import json
from math import cos, hypot, pi, sin

import numpy as np

from . import three_steps as t

SAVED = json.loads(t.OUT.read_text())


def close(a, b, tol=3e-14):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0)


def test_registered_controls_and_electric_closure():
    links = t.pair_kick.c.waves.wiring(False)
    assert SAVED["holders"] == list(t.PATH) and SAVED["priority"] == [19, 23]
    assert SAVED["manifest_sha256"] == t.pair_kick.c.waves.step.PIN
    assert [links[k] for k in t.EDGES] == SAVED["priority"]
    for saved in SAVED["controls"]:
        f = saved["f"]
        current = t.control(f)
        assert current["exterior"] == saved["exterior"]
        close(current["gain"], saved["gain"])
        for key in ("even", "odd"):
            for field in ("history", "copied"):
                close(current[key][field], saved[key][field])
        for pair in ((1, 1), (1, 2), (2, 2)):
            s = t.sector(f, pair)
            assert s.layers == ((0,), (1,))
            for j, field in zip(t.locations(s), s.fluxes, strict=True):
                assert field == (f + 4 * (j >= 1), f + 4 * (j == 2))
                flow = Counter()
                for x, y, value in saved["exterior"] + [
                    [*k, v] for k, v in zip(t.EDGES, field, strict=True)
                ]:
                    assert links[x, y] == links[y, x] > 0
                    flow[x] += value
                    flow[y] -= value
                assert {i: v for i, v in flow.items() if v} == {
                    **dict.fromkeys(t.PATH, 1),
                    2966: 1,
                    t.PATH[j]: -3,
                }


def test_two_paths_and_measured_mirror():
    g = pi / 4
    for line in SAVED["controls"]:
        f = line["f"]
        d = (f + 2) / 27
        w = hypot(g, d)
        h = cos(w) + 1j * d * sin(w) / w
        y = g * sin(w) / w
        for arm, phase in (("even", 1), ("odd", -1j)):
            row = line[arm]
            close(row["history"][1], [1 - y**2, y**2, 0])
            close(row["history"][2], [1 - y**2, y**2 - y**4, y**4])
            paths = [h**2 * phase, -(y**2) * h * np.exp(-1j * (3 * d + g))]
            ret = abs(sum(paths)) ** 2
            close(row["history"][3], [ret, 1 - ret - y**4, y**4])
            copied = sum(abs(x) ** 2 for x in paths)
            close(row["copied"], [copied, 1 - copied - y**4, y**4])
        # Imaginary and real odd-even coherence and longer unmonitored histories.
        for a in (1, -1, 1j, 0.25 - 0.5j):
            state = np.array([1, a]) / hypot(1, abs(a))
            mirror = np.conj(state) * [1, -1]
            for n in (0, 1, 2, 3, 4, 7, 23):

                def run(bias, coeff, n=n):
                    s = t.sector(bias)
                    return t.read(s, s.evolve(n, t.columns(s) @ coeff))

                close(run(f, state), run(-4 - f, mirror))
                if n == 3:
                    p = abs(state[0] - state[1]) ** 2 / 2
                    close(
                        run(f, state),
                        line["even"]["history"][3]
                        + np.array([-1, 1, 0]) * p * line["gain"],
                    )


def test_handoff_vs_independent_two_write_calorimeter():
    old = json.loads(t.dark.OUT.read_text())["runs"]
    gain = SAVED["controls"][0]["gain"]
    for trial in SAVED["pulse"]:
        n, width = trial["sweeps"], trial["width"]
        ref = next(r for r in old if (r["sweeps"], r["width"]) == (n, width))
        replay = t.trial(n, width, gain)
        for key in trial:
            close(trial[key], replay[key], 2e-8 if key == "inferred" else 3e-14)
        price = ref["contact"] / (2 * n)
        count, c = trial["choices"], trial["blank"]
        close(c, 1 / (1 + ref["occupied_slope"]))
        close(trial["measured_odd_sum"], price * c)
        close(trial["inferred"], ref["contact"], 2e-8)
        for row, cal in zip(trial["locations"], SAVED["controls"], strict=True):
            jump = cal["gain"] * price * c / count
            close(row, cal["even"]["history"][3] + jump * np.array([-1, 1, 0]))
        # A sharp read of the source positions leaves only the count contribution.
        close(
            SAVED["controls"][0]["even"]["history"][3][0] - trial["copied_source"][0],
            gain * (1 - c) / count,
        )
