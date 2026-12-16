"""Check the held signs and face derivatives from independent raw (E,b) writes."""

import json
from fractions import Fraction as F

from . import q_aperture as q


def test_replay_and_transfer():
    data = json.loads(q.OUT.read_text())
    assert data == json.loads(json.dumps(q.report()))
    p, h, s, order = q.run.setup()
    g = p.chart
    advance = q.run.bs.pw.iw.wave.advance
    for name, rec in data["readers"].items():
        d = tuple(rec["link"])
        assert d == q.run.LINK(*q.LINKS[name])
        fs = g.index[d], g.index[d[::-1]]
        trials = [(q.run.launch(h, s, i), [F()] * len(g.area)) for i in order]
        for stop, pair in enumerate(rec["face_slopes"], 1):
            trials = [advance(g, *start) for start in trials]
            if stop < rec["stop"]:
                assert len({e[d] for e, b in trials}) == 1
            for f, expected in zip(fs, pair, strict=True):
                # At the uniform reference the derivative is the contrast
                # of the four energies about the common mean field.
                power = []
                for e, b in trials:
                    z = (b[f] - sum(bb[f] for _, bb in trials) / 4) / (3 * g.area[f])
                    electric = [
                        e[r] - sum(ee[r] for ee, _ in trials) / 4 for r in g.boundary[f]
                    ]
                    power.append(
                        sum((v - z) ** 2 for v in electric) / 2
                        + (9 * g.area[f] - F(len(electric), 2)) * z * z
                    )
                assert q.run.slope(power) * 6561 == expected
        raw = [81 * e[d] for e, b in trials]
        assert rec["electric_times_81"] == raw
        signal = [
            27 * (b[fs[0]] / g.area[fs[0]] - b[fs[1]] / g.area[fs[1]])
            for e, b in trials
        ]
        gain = rec["pilot_times_81"][0]
        assert set(rec["magnetic_centred_times_81"]) == {0, -abs(gain), abs(gain)}
        for i in range(4):
            for j in range(4):
                assert signal[i] - signal[j] == raw[i] - raw[j]
        assert (
            q.run.slope([F((x - sum(signal) / 4) ** 2, gain**2) for x in signal])
            == rec["target_bits"]
        )


def test_no_common_aperture_and_sign_control():
    data = json.loads(q.OUT.read_text())
    r = data["readers"]
    assert data["minimum_abs_determinant"] == 77228
    for key in ("S", "R", "C*", "D*"):
        assert r[key]["area"] == [1, 1] and r[key]["stop"] == 2
    assert r["S"]["face_slopes"] == [[162, 0], [900, 80]]
    assert r["R"]["face_slopes"] == [[162, 0], [818, -2]]
    for key in ("S", "R"):
        prediction = F(r[key]["face_slopes"][-1][1], 41)
        assert abs(prediction - r[key]["target_bits"]) == F(39, 41)
    assert r["R"]["pilot_times_81"] == [-2, -2, -4]
    assert r["S"]["pilot_times_81"] == [-2, 2, 0]
    c, d = r["C*"], r["D*"]
    assert c["link"][0] == d["link"][0]
    assert c["link_slope"] == 4 * d["link_slope"] == 16
    assert c["target_bits"] == d["target_bits"] == 1
    # Test a common affine display on the pilot and the scored link.
    # Doubling the gain only on the pilot quarters the variance estimate.
    for k in r.values():
        a = k["pilot_times_81"][0]
        x = k["electric_times_81"]
        mean = sum(map(F, x)) / 4
        for gain in (F(-3), F(5, 4)):
            y = [gain * z + 7 for z in x]
            pilot = gain * (17 + a) - gain * 17
            score = q.run.slope([((z - (gain * mean + 7)) / pilot) ** 2 for z in y])
            assert score == k["target_bits"]
            wrong = q.run.slope(
                [((z - (gain * mean + 7)) / (2 * pilot)) ** 2 for z in y]
            )
            assert wrong == score / 4 != k["target_bits"]


def test_first_bk_and_modular_controls():
    data = json.loads(q.OUT.read_text())
    report = data["readers"]["BK"]
    assert report["stop"] == 1 and report["target_bits"] == -1
    assert report["electric_times_81"] == [-81, -117, -117, -153]
    assert report["pilot_times_81"] == [-36, -36, -72]
    assert report["face_slopes"] == [[-2592, -2754]]
    p, h, s, order = q.run.setup()
    g = p.chart
    edge = h["B"], h["K"]
    for key, out in data["backgrounds"].items():
        if key == "five":
            es = q.qw.fields(g, h, s, order, "DE")
            for e in es:
                for d in g.boundary[g.index[h["E"], h["D"]]]:
                    q.fb.add(e, d, -5)
        else:
            es = q.qw.fields(g, h, s, order, key)
        actual = []
        for e, j in zip(es, order, strict=True):
            ee, _ = q.run.bs.pw.iw.wave.advance(g, e, [F()] * len(g.area))
            actual.append(ee[edge])
            if ee[edge] == -2:
                labels = dict(zip(s.owners, s.words[j], strict=True))
                labels[h["K"]] = 1
                if labels[h["B"]] == 5:
                    assert q.run.bs.fr.release(p, edge, ee, labels) == 4
                    assert ee[edge] == 2 and labels[h["K"]] == 5
                else:
                    assert labels[h["B"]] == labels[h["K"]] == 1
        assert (
            len(
                {
                    81 * x - v
                    for x, v in zip(actual, report["electric_times_81"], strict=True)
                }
            )
            == 1
        )
        assert out["K_lower"] == [
            int(e == -2 and "B" in w) for e, w in zip(actual, q.run.WORDS, strict=True)
        ]
        assert all(e == -2 or abs(e + 2) >= F(1, 9) for e in actual)
        if key in ("DL", "loop", "IV", "V"):
            assert actual == [F(i, 9) for i in (-10, -14, -14, -18)] and out[
                "trigger"
            ] == ["BC"]
        elif key == "five":
            assert actual == [F(i, 9) for i in (-14, -18, -18, -22)] and out[
                "trigger"
            ] == ["AC", "BD"]
        else:
            assert not out["trigger"]
