"""Audit the finite impulse witnesses using only recorded differences."""

import gzip
import json
from base64 import b64decode
from hashlib import sha256
from itertools import combinations
from math import sqrt

import numpy as np
import pytest

from model.candidate_laws.chime import sphere
from model.candidate_laws.unison_thread import law
from model.candidate_laws.unison_thread.local_signal.feedback import full_digest
from model.candidate_laws.unison_thread.reading_check import check_readings
from model.candidate_laws.unison_thread.seat_diamond import settle as diamond
from model.candidate_laws.unison_thread.seat_wave import impulse, pulse_data
from model.candidate_laws.unison_thread.seat_wave.test_wave import chart

pytestmark = pytest.mark.usefixtures("archive_arithmetic")

HERE = pulse_data.HERE
MASKS = (0, 1, 2, 3, 5, 6)
TOL = 1e-9


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-12)


@pytest.fixture(scope="module")
def panel():
    source = json.loads(gzip.decompress(diamond.ARCHIVE.read_bytes()))
    assert source["pin"] == diamond.pin()
    rows = [
        r for r in source["rows"] if r["setting"][-1] == 0 and len(r["setting"][1]) <= 2
    ]
    assert len(rows) == 160
    with np.load(HERE / "impulses.npz", allow_pickle=False) as archive:
        data = dict(archive)
    assert (
        data["plan"].item()
        == sha256((HERE / "IMPULSE_PLAN.md").read_bytes()).hexdigest()
    )
    assert list(data["full"]) == [r["full"] for r in rows]
    assert len(set(data["full"])) == len(rows)
    for i, row in enumerate(rows):
        w = np.frombuffer(b64decode(row["words"]), "u1").astype(int)
        assert np.array_equal(data["w"][i], w)
        win = np.unpackbits(np.frombuffer(b64decode(row["winners"]), "u1"))
        a, b, x, y = (w // k % 3 for k in (27, 9, 3, 1))
        assert np.all(w <= 80) and np.all(x + y == a + b)
        assert np.all(x == (a + b + win) // 2)
        assert row["writes"] >= 5 and len(set(row["local"])) == 4
    return rows, data


def test_replay_two_impulses_and_their_sum(panel):
    rows, data = panel
    witness = [(), (170,), (173,), (170, 173)]
    # Baseline plus three changed settings. Rebuild the complete
    # settlements. Compare both sealed packets and every write-4 slot.
    rng = np.random.default_rng(1552002)
    rng.integers(7, size=320)
    rng.permutation(320)
    noise = rng.standard_normal((5, 2088))
    for swap in witness:
        i = next(i for i, r in enumerate(rows) if r["setting"] == [0, list(swap), 0])
        row = rows[i]
        sample = diamond.execute((0, swap, 0))
        assert full_digest(sample) == row["full"]
        left, t, hands, s = law.deliver(*sample, 105)
        right, copy, q, v = law.deliver(*sample, 107)
        assert left == right and "seed" not in left and np.array_equal(hands, q)
        assert left["passes"] == row["writes"] == 21
        for seat, receipt, digest in zip(
            (105, 107), (s, v), row["local"][2:], strict=True
        ):
            assert receipt["receiver"] == seat
            assert receipt["active_sha256"] == row["active"]
            assert receipt["local_sha256"] == digest
            assert (
                receipt["last_repair"]
                == 21
                < receipt["last_receipt"]
                == receipt["seal"] - 1
            )
        prefix = sha256()
        for field in ("lo", "hi", "lab", "rate", "close"):
            np.testing.assert_array_equal(t[field], copy[field], strict=True)
            prefix.update(t[field][:3].tobytes())
        for field in ("lab", "rate"):
            prefix.update(t[field][3].tobytes())
        assert data["prefix"][i] == prefix.hexdigest() == data["prefix"][0]
        (lo, hi), c, weight = chart(left)
        assert np.array_equal(c, data["c"])
        code = sphere._codes(left).reshape(320, 21, 3)[:, 3].astype(int)
        for a, b, expected in [(lo, hi, data["w"][i].astype(int)), (hi, lo, None)]:
            slot = (t["lab"][3, a] == b[:, None]).argmax(1)
            raw = code[a, slot]
            if expected is not None:
                assert np.array_equal(raw, expected)
            else:
                reverse = (
                    27 * (raw // 9 % 3) + 9 * (raw // 27) + 3 * (raw % 3) + raw // 3 % 3
                )
                assert np.array_equal(reverse, data["w"][i])
        # The draw order changes at 4 only. The error in opening 5
        # and the loop meter stream agree across these preparations.
        offers = sqrt(6) * noise[:, :960].reshape(5, 2, 480)
        offers[3][:, list(swap)] = offers[3][::-1, list(swap)].copy()
        close(t["lo"][:5] - t["hi"][:5], offers[:, 0] - offers[:, 1])
        means = (t["lo"][:5] + t["hi"][:5]) / 2
        close(
            means[1:] - offers.mean(1)[1:], t["close"][:4] - sqrt(3) * noise[:4, -480:]
        )
        assert np.array_equal(data["opening"][i], means[4])
        assert np.array_equal(data["traces"][i], t["rate"][4])
        # SD of the edge-170 contrast for four independent histories.
        close(
            sqrt(4 * 39 / 25) * np.linalg.norm(weight * c[:, 170] / 3), 1.17756811551038
        )


def groups(panel):
    rows, data = panel
    chart = data["c"].astype(float)
    report = json.loads((HERE / "impulse.json").read_bytes())
    assert tuple(report) == tuple(map(str, MASKS))
    for m in MASKS:
        idx = [i for i, r in enumerate(rows) if r["setting"][0] == m]
        settings = [tuple(rows[i]["setting"][1]) for i in idx]
        assert settings == sorted(set(settings)) and settings[0] == ()
        assert len(set(data["prefix"][idx])) == 1
        assert len({rows[i]["prefix"] for i in idx}) == 1
        words = data["w"][idx].astype(int)
        # Transfer out of the upper endpoint is transfer into the lower.
        gain = words // 9 % 3 - words % 3
        d = gain - gain[0]
        opening = data["opening"][idx]
        close(opening - opening[0], d)
        raw = data["traces"][idx]
        z = raw[:, :, ::2] + 1j * raw[:, :, 1::2]
        delta = z - z[0]
        yield m, settings, report[str(m)], d, delta, chart


def test_pair_constraints_and_linear_obstruction(panel):
    check_readings(impulse.report(), json.loads((HERE / "impulse.json").read_bytes()))
    counts = [0, 0]
    for m, settings, row, d, delta, c in groups(panel):
        curl = d @ c.T
        response = (delta.imag @ np.array([0.4, -0.6])) * (2 / abs(c).sum(1)) @ c
        pairs = np.array(list(combinations(range(len(d)), 2)))
        left, right = pairs.T
        assert len(pairs) == row["pairs"] and row["count"] == len(settings)
        x = d[left] - d[right]
        y = response[left] - response[right]
        work = np.sum(x * y, axis=1)
        assert (work < -TOL).sum() == row["negative"]
        assert (work > 4 * np.sum(x * x, axis=1) + TOL).sum() == row["upper_fail"]
        assert (np.sum(y * y, axis=1) > 4 * work + TOL).sum() == row["norm_fail"]
        close(work.min(), row["worst"]["work"])

        def exchange(i, j):
            return np.sum(d[i] * response[j] - d[j] * response[i], axis=-1)

        error = np.max(abs(exchange(left, right)))
        close(error, row["reciprocity"])
        close(
            error, abs(exchange(*(settings.index(tuple(k)) for k in row["asymmetry"])))
        )
        assert error > 0.03
        # Search all additive changes, with no symmetry or positivity
        # restriction on a putative common map. The two offers alone
        # need not create additive gains. Require exact vector equality.
        largest = 0
        for k, pair in enumerate(settings):
            if len(pair) != 2 or any((e,) not in settings for e in pair):
                continue
            i, j = (settings.index((e,)) for e in pair)
            if not np.array_equal(d[k], d[i] + d[j]):
                continue
            overlap = np.flatnonzero(curl[i] * curl[j])
            gap = response[k] - response[i] - response[j]
            peak = np.max(abs(gap))
            largest = max(largest, peak)
            counts[int(len(overlap) > 0)] += 1
            assert (peak > TOL) == (len(overlap) > 0)
            if m == 0 and pair == (170, 173):
                assert overlap.tolist() == [30]
                close(curl[[i, j, k], 30], [-1, -2, -3])
                close(gap[170], -0.023632698960201)
        assert largest > 0.003
    assert counts == [34, 32]


def test_phase_held_out_on_each_ring(panel):
    for _, settings, row, d, z, c in groups(panel):
        curl = (d @ c.T).astype(int)
        prediction = row["prediction"]
        single = np.array([len(k) == 1 for k in settings])
        train = {}
        # First nonzero single in archive order only. Use integer powers
        # of a unit phase. Predict each of the two complex differences.
        unit = np.exp(1j * np.array([1 / 9, -1 / 6]))
        for i in np.flatnonzero(single):
            for ring in np.flatnonzero(curl[i]):
                if ring not in train:
                    u = curl[i, ring]
                    train[ring] = i, u, z[i, ring] / (unit**u - 1)
        assert len(train) == prediction["trained"]
        errors = {k: [] for k in ("repeat", "new", "repeat_double", "new_double")}
        zero = missing = 0
        for i in range(1, len(settings)):
            zero += np.count_nonzero(curl[i] == 0)
            assert np.max(abs(z[i, curl[i] == 0])) < TOL
            for ring in np.flatnonzero(curl[i]):
                if ring not in train:
                    missing += 1
                    continue
                source, u, amplitude = train[ring]
                if i == source:
                    continue
                x = curl[i, ring]
                phase = amplitude * (unit**x - 1)
                linear = z[source, ring] * x / u
                actual = z[i, ring]
                results = [
                    np.max(abs(phase - actual)),
                    np.max(abs(linear - actual)),
                    np.max(abs(actual)),
                ]
                key = "repeat" if u == x else "new"
                errors[key].append(results)
                if not single[i]:
                    errors[key + "_double"].append(results)
        assert zero == prediction["zero"]
        assert missing == prediction["no_training"]
        for key, items in errors.items():
            expected = prediction[key]
            assert len(items) == expected["count"]
            phase, linear, signal = np.array(items).T
            close(
                [phase.max(), linear.max(), signal.max()],
                [expected["max_error"], expected["linear"], expected["signal"]],
            )
            assert phase.max() < TOL
            assert (linear > TOL).sum() == expected["linear_fails"]


def test_potential_and_price(panel):
    from model.candidate_laws.unison_thread.seat_wave import potential

    saved = json.loads((HERE / "potential.json").read_bytes())
    check_readings(potential.report(), saved)
    assert sum(len(z["isolated"]) for z in saved.values()) == 12
    for m, settings, w, opening, rates, c in pulse_data.read():
        z = saved[str(m)]
        weight = 6 / abs(c).sum(1)
        values = rates[:, :, 0] + rates[:, :, 2]
        energies = -(values - values[0]) @ weight / 5
        assert z["negative"] == z["both"] and z["positive"] == 0
        assert z["force_error"] < TOL and z["energy_error"] < TOL
        assert z["quadratic_error"] > 1e-4 and z["linear_force_error"] > 1e-4
        assert all(r["positive"] and r["lower"] > 0 for r in z["rings"])
        for row in z["isolated"]:
            edge = row["edge"]
            idx = settings.index((edge,))
            close(energies[idx], row["measured_difference"])
            step = c[:, edge] * row["gain"]
            predicted = 0
            for v in np.flatnonzero(step):
                for offset, angle in ((0, step[v] / 9), (2, -step[v] / 6)):
                    shift = complex(
                        *(
                            rates[idx, v, offset : offset + 2]
                            - rates[0, v, offset : offset + 2]
                        )
                    )
                    baseline = shift / np.expm1(1j * angle)
                    midpoint = baseline * np.exp(0.5j * angle)
                    predicted += weight[v] * midpoint.real * (1 - np.cos(angle / 2)) / 5
            close(predicted, row["excess"])
            close(predicted + 1 / 48, row["total"])
