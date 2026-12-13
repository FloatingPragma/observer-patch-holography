import json
from fractions import Fraction as Q

import mpmath as mp

from . import read as r


def saved():
    return json.loads((r.HERE / "record.json").read_bytes())


def test_complete_replay():
    assert r.read() == saved()


def test_direct_free_step_at_each_alias():
    # Separate split field implementation, with common integer denominators.
    m = json.loads((r.ray.marker.FIELD / "manifest.json").read_bytes())
    ss = json.loads(r.ray.MODES.read_bytes())["sharp"]["strict_seams"]
    words = {v: k for k, v in r.ray.preparations.witness(m["seed"], ss).items()}
    C, _ = r.aperture(m)

    def sample(j, age, shot):
        e = [0] * len(C)
        for source, charge in zip(ss, words[shot], strict=True):
            e[source["edge"]] = charge
        q = [0] * 27
        for _ in range(age):
            # q = 9^t B_t / 3.
            q = [9 * v for v in q]
            for value, row in zip(e, C, strict=True):
                for a, s in row:
                    q[a] -= s * value
            for i, row in enumerate(C):
                e[i] = 9 * e[i] + sum(s * q[a] for a, s in row)
        return Q(e[j], 9**age)

    for row in saved()["contacts"]:
        i = row["edge"]
        assert abs(sample(i, row["age"], 0)) == Q(row["magnitude"])
        alias = row["other"]
        delta = abs(abs(sample(i, alias["age"], alias["shot"])) - Q(row["magnitude"]))
        assert delta * r.SCALE // 1 == alias["gap_floor"]
        assert delta > 2 * Q(row["error"])
        if i != 70:
            assert delta < 2 * Q(1, 10**6)
    # Without a pulse there are many zeros.
    blank = next(k for k, y in words.items() if not any(y))
    assert sample(1, 2, blank) == sample(1, 3, blank) == sample(1, 2, 0) == 0


def test_delayed_hand_and_phase_precision():
    rates = [r.clocks(k) for k in range(3001)]
    with mp.workdps(40):
        for n, v in enumerate(rates):
            expected = (
                3 * mp.sin(mp.mpf(2 * n) / 27) ** 2 + mp.sin(mp.mpf(n) / 24) ** 2
            ) / 5
            assert abs(v - expected * r.SCALE) < 2
    for hand in saved()["hands"]:
        n = hand["count"]

        def accepts(k, error):
            return abs(rates[k] - hand["rate_scaled"]) < r.SCALE * error

        assert accepts(n, Q(1, 10**5))
        assert all(not accepts(k, Q(1, 10**5)) for k in [n - 1, n + 1, hand["closest"]])
        assert accepts(hand["closest"], Q(1, 1000))


def test_budget_for_unsigned_weak_response():
    with mp.workdps(40):
        for row in saved()["contacts"][2:]:

            def real(s):
                a = Q(s)
                return mp.mpf(a.numerator) / a.denominator

            x, d = real(row["magnitude"]), real(row["error"])
            for f in (x - 2 * d, x + 2 * d):
                contrast = abs(mp.sin(x / 27) ** 2 - mp.sin(f / 27) ** 2) / 3
                assert contrast > 2 * real(row["weak_rate_tolerance"])


def test_one_exposure_calibrates_each_counter():
    parent = json.loads((r.transfer.HERE / "record.json").read_bytes())
    rates = saved()["hands"]
    for hand, pair in zip(rates, parent["stations"], strict=True):
        age = hand["count"]
        signal = pair["signal"]
        for changed in (age - 1, age, age + 1):
            lo, hi = r.exposures(
                abs(Q(signal["field"])),
                Q(1, 2000000),
                Q(str(signal["per_trial"])),
                r.clocks(changed),
            )
            assert changed - 1 < lo < changed < hi < changed + 1
            assert (lo <= age <= hi) == (changed == age)
