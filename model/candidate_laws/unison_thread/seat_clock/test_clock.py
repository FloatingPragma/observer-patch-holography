"""Comparisons of the archived measurements with two prediction methods."""

import json

import numpy as np
import pytest

from .. import law
from ..reading_check import check_readings
from ..seat_radar import read as radar
from . import clock, independent, packet, pulse, signal, support


def load(name):
    return json.loads((packet.HERE / (name + ".json")).read_bytes())


@pytest.mark.parametrize("key", clock.FILES)
def test_common_appointments_and_detectors(key):
    h, tape, y = clock.read(key)
    full, lab, n = radar.packet(key)
    assert h["passes"] == n and "seed" not in h
    np.testing.assert_array_equal(lab[:n], tape["lab"])
    with np.load(radar.SOURCE / radar.PINS[key][0], allow_pickle=False) as data:
        np.testing.assert_array_equal(
            tape["lo"][0] - tape["hi"][0], data[key + "_opening"]
        )
    words = clock.sphere._codes(h)
    np.testing.assert_array_equal(words, clock.sphere._codes(full)[:, : 3 * n])
    np.testing.assert_array_equal(law.trigger(words.reshape(1280, n, 3)).T, y != 0)
    _, clean = radar.select(full, lab, n)
    rows = {r["origin"]: r for r in clock.routes(h, lab[:n]) if not r["ambiguous"]}
    assert len(rows) == len(clean) == 48
    for r in clean:
        item = rows[r["origin"]]
        assert (item["t"], item["j"]) == (r["t"], r["j"])
        assert item["closes"][1 : r["t"]] == r["closes"]
        assert [t for t in item["moving"] if t < r["t"]] == r["moving"]
    for (m, n, B), span in zip(clock.WITNESS[key], support.selected(key), strict=True):
        assert (m, n, B) == (span["moves"], span["waits"], span["B"])


@pytest.mark.parametrize("key", clock.FILES)
def test_reports_and_direct_clocks_at_witness(key, monkeypatch):
    # Count the actual centres scored, independently of the search's visit counter.
    # The point-score calibration has zero radii and visits no boxes.
    visits = {}
    loss = clock.Test.loss

    def counted(test, points, radii):
        if radii[0]:
            kind = "joint" if radii[1] else "fixed"
            item = len(test.y), kind
            previous, count = visits.get(item, (test, 0))
            assert previous is test
            visits[item] = test, count + len(points)
        return loss(test, points, radii)

    expected = load("results")[key]
    with monkeypatch.context() as patch:
        patch.setattr(clock.Test, "loss", counted)
        actual = clock.calculate(key)
    for x in (actual, expected):
        assert x.pop("max_error") <= clock.PAD
    for name in ("clean", "routed"):
        for kind in ("fixed", "joint"):
            test, count = visits.pop((actual[name]["n"], kind))
            live, saved = actual[name][kind], expected[name][kind]
            assert live.pop("boxes") == count
            if count != saved["boxes"]:
                # Fused dot products can break an exact tie between the lower
                # corner and a witness. Replay with separate products and sums
                # and require the complete archived enclosure, count included.
                def separate(points):
                    terms = points[:, None, :] * test.cuts
                    return np.max(terms.sum(axis=2), axis=1) ** 2

                with monkeypatch.context() as patch:
                    patch.setattr(test, "cost", separate)
                    check_readings(test.enclose(fixed=kind == "fixed"), saved)
            saved.pop("boxes")
    assert not visits
    check_readings(actual, expected)
    h, tape, y = clock.read(key)
    rows = clock.routes(h, tape["lab"])
    points = np.array(
        [
            expected[name][kind]["witness"]
            for name in ("clean", "routed")
            for kind in ("fixed", "joint")
        ]
    )
    p = independent.probabilities(h, tape, rows, np.vstack([points, [1, 1]]))
    seqs = clock.forecast.transforms(h, tape, rows)
    polynomials = [clock.polynomial(r, g) for r, g in zip(rows, seqs, strict=True)]
    approx = clock.Response(rows, polynomials).evaluate(points)[0]
    np.testing.assert_allclose(p[:, :4], approx, atol=clock.PAD, rtol=0)
    signed = np.array([y[r["t"] - 1, r["j"]] for r in rows])
    prob = np.where(signed[:, None] > 0, p, 1 - p)
    for i in range(4):
        mask = np.array([i >= 2 or not r["ambiguous"] for r in rows])
        value = np.log((prob[mask, -1] - clock.PAD) / (prob[mask, i] + clock.PAD)).sum()
        assert value <= clock.LIMIT


def exclude(model, signs, key):
    # Independent spatial subdivision. Upper-bound *each* likelihood term
    # before multiplication. No cancellation of linear terms across signs.
    # The remainder uses the squared spectral diameter without subtracting
    # an estimated Hessian. Keep boxes even if they only touch the boundary.
    test = clock.Test(model, signs, None, key)
    radius = 1.0
    centre = np.ones((1, 2))
    for _ in range(15):
        remain = []
        for box in np.array_split(centre, (len(centre) + 127) // 128):
            p, grad = model.evaluate(box)
            upper = np.where(signs[:, None] > 0, p, 1 - p) + clock.PAD
            upper += radius * (abs(grad[0]) + abs(grad[1]))
            upper += (
                0.5
                * (radius * clock.W * clock.RATIO * model.length.sum(1)[:, None]) ** 2
            )
            lower = test.numerator - np.log(upper).sum(0)
            remain.append(box[lower <= clock.LIMIT + 1e-6])
        keep = np.vstack(remain)
        if not len(keep):
            return True
        radius /= 2
        shifts = np.array([[-1, -1], [-1, 1], [1, -1], [1, 1]])
        centre = (keep[:, None, :] + shifts * radius).reshape(-1, 2)
        centre = centre[test.cost(centre - radius) <= 1 + 1e-10]
        if not len(centre):
            return True
    return False


@pytest.mark.parametrize("key", clock.FILES)
def test_second_envelope(key):
    h, tape, y = clock.read(key)
    rows = clock.routes(h, tape["lab"])
    seq = clock.forecast.transforms(h, tape, rows)
    polys = [clock.polynomial(r, z) for r, z in zip(rows, seq, strict=True)]
    for name in ["routed"] if key == "1963001" else ["clean", "routed"]:
        idx = [i for i, r in enumerate(rows) if name == "routed" or not r["ambiguous"]]
        cohort = [rows[i] for i in idx]
        model = clock.Response(cohort, [polys[i] for i in idx])
        answers = np.array([y[r["t"] - 1, r["j"]] for r in cohort])
        assert exclude(model, answers, key)


def test_support():
    data = load("support")
    for key in data:
        assert support.read(key) == data[key]
        for item in data[key]:
            for field in ("lower_p", "upper_f", "past_1", "future_1"):
                q = item["queries"][field]
                assert q["excluded"] and all(
                    not row[1] and not row[2] for row in q["history"]
                )


def test_source_and_return():
    doc = signal.report()
    check_readings(doc, load("signal"))
    meta, rows = pulse.read()
    _, _, sign = clock.read(str(pulse.SEED))
    np.testing.assert_array_equal(sign[:, 0], rows["00"]["sign"][: len(sign)])
    for key, case in meta.items():
        route = case["route"]
        assert not route["ambiguous"] and (route["t"], route["j"], route["answer"]) == (
            23,
            541,
            -1,
        )
        assert route["closes"][20:23] == [543, 540 if key[0] == "0" else 543, 541]
        assert rows[key]["source_words"].tolist() == [
            10,
            10,
            12 if key[0] == "0" else 10,
        ]
    assert doc["reach"]["sources"] == [[21, 1796]]
    assert doc["onset"]["close"][0] == doc["reach"]["earliest"] == 31
    assert doc["all_common"]["resolved"] and not doc["before_contacts"]["resolved"]
    assert doc["early"]["distance"] == 0
