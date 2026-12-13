"""Independent field, calibration, relay and ambiguity checks."""

from math import cos, exp, sin

import numpy as np
import pytest

from . import weak_site as s


@pytest.fixture(scope="module")
def result():
    return s.run()


def inside(x, interval):
    return interval[0] <= x <= interval[1]


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def test_arms_and_controls():
    _, edges, ids, home, initial, D, B, _ = s.source()
    assert len(home) == 349 and sum(s.Q[x] for x in home.values()) == 0
    assert {e for e in edges if 664 in e} == {(664, 667), (664, 688), (664, 996)}
    for pair in s.PAIRS:
        record, values = s.stage(pair)
        tags, e = {i: i for i in home}, initial.copy()
        for a, b in record["word"]:
            e[edges.index((a, b))] += s.Q[home[tags[b]]]-s.Q[home[tags[a]]]
            tags[a], tags[b] = tags[b], tags[a]
        assert max(abs(e-values)) < 1e-12
        if pair[1] == "C":
            assert [tags[j] for j in s.PEERS] == [670, 644, 1016]
        assert home[tags[691]] == (5 if pair[0] in "UV" else 1)
        for j in s.PEERS:
            word = {i: home[tags[i]] for i in home}
            assert [word[664], word[j]] == [s.LABEL[k] for k in pair]
            word[664], word[j] = word[j], word[664]
            assert all({word[x], word[y]} != {0, 6} for x, y in edges)
            shifted = e.copy()
            shifted[edges.index((664, j))] += record["write"][0]
            assert np.max(abs(D@shifted-[s.Q[word[i]] for i in ids])) < 1e-9
    assert np.max(abs(B.T@initial)) < 1e-10


def test_two_trajectories_and_ground_overlap():
    # Compare early and late mean readings directly, including the field
    # disturbance. Use their final phase-space distance for visibility.
    _, edges, _, _, _, _, b, _ = s.source()
    u, freq, vt = np.linalg.svd(b, full_matrices=False)
    for pair in ("LC", "DU", "VC"):
        receipt, initial = s.stage(pair)
        write = receipt["write"][0]
        z = s.contrasts(pair, {}, pulse=True)
        for k, peer in enumerate(s.PEERS):
            slot = edges.index((664, peer))
            e = np.tile((initial+2*b[:, 0]-b[:, 1])[:, None], (1, 2))
            f = np.zeros((b.shape[1], 2))
            impulse = np.zeros(len(edges))
            impulse[slot] = write
            e[:, 1] += impulse
            angle = 0.
            for n in range(1, s.WAITS+1):
                angle -= write*sum(e[slot])/108
                f -= b.T@e/3
                e += b@f/3
                if n in (1, 2, 9, 27):
                    x = u.T@(e[:, 1]-e[:, 0]-impulse)
                    y = vt@(f[:, 1]-f[:, 0])
                    metric = x*x+y*y-freq*x*y/3
                    contrast = exp(-sum(metric/(72*freq*np.sqrt(1-freq**2/36))))
                    assert abs(z[n, k]-contrast*complex(cos(angle), sin(angle))) < 1e-12


def test_passive_gain_held_words_and_retained_tie(result):
    for name in ("native", "wave", "changed", "sender", "receiver", "distinctions",
                 "half_plus_clock", "selective"):
        data = result[name]
        gain = 1/216 if name in ("changed", "half_plus_clock") else 1/108
        assert inside(gain, data["gain"])
        assert data["minimum_visibility"] > .89 and data["maximum_increment"] < .34
        assert inside(3*gain, data["readings"][1]["self_phase"])
        if 27 in data["readings"]:
            assert inside(27, data["elapsed"])
            assert inside(16*gain/3, data["readings"][2]["self_phase"])
        for key, held in data["held"].items():
            assert overlap(held, data["actual"][key])
        planted = dict(L=1/8, U=-1/36, D=1/12, C=1/72) if name == "distinctions" else {}
        if name in ("sender", "half_plus_clock"):
            planted["L"] = -1/24
        for reading in data["readings"].values():
            for stock in ("L", "U", "D", "C"):
                assert inside(planted.get(stock, 0), reading[stock])
    for name in ("native", "wave", "receiver"):
        assert inside(.25, result[name]["hand"])
    assert inside(.140625, result["sender"]["hand"])
    assert not overlap(result["half_plus_clock"]["readings"][1]["L"],
                       result["selective"]["readings"][1]["L"])
    assert np.allclose(result["tied"], [(1+cos(.75))/2, (1-sin(.75))/2])
    assert not overlap(result["native"]["readings"][27]["self_phase"], [.75, .75])


def test_remaining_reference_and_matched_background():
    # A shift at A and its three peers alone is as invisible on these
    # probes as a spatially constant price on the full delivery.
    stock = {"L": 1/8, "D": .2, "U": .01, "V": -.03, "C": -.1}
    prices = {(i, x): v for i in (664, 667, 688, 996) for x, v in stock.items()}
    for pair in s.PAIRS:
        z = s.contrasts(pair, {})
        assert np.array_equal(z, s.contrasts(pair, prices))
        assert np.array_equal(z, s.contrasts(pair, {(691, "L"): .2}))
    quiet, wave = (s.contrasts("LC", {}, pulse=x) for x in (False, True))
    assert np.max(abs(wave-quiet)) > .1
    assert np.max(abs(np.prod(wave, axis=1)-np.prod(quiet, axis=1))) < 1e-12
    wrong = quiet.copy()
    wrong[:, 0] = wave[:, 0]
    assert np.angle(np.prod(wrong[1])/np.prod(quiet[1])) == pytest.approx(2/27)
    with pytest.raises(ArithmeticError, match="Unresolved"):
        s.angles(np.zeros((2, 3), complex))
