"""Regression checks on the seven sealed windows. Perturbations are reader controls."""

from collections import Counter
import json

import numpy as np
import pytest

from .. import window
from . import audit, read, settle


def _compare(actual, expected):
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        for key in expected:
            _compare(actual[key], expected[key])
    elif isinstance(expected, list):
        for x, y in zip(actual, expected, strict=True):
            _compare(x, y)
    elif isinstance(expected, float):
        assert actual == pytest.approx(expected, rel=1e-7, abs=1e-8)
    else:
        assert actual == expected


def test_all_sealed_forecasts_and_panel_scores():
    report = read.report()
    _compare(report, json.loads((settle.HERE / "results.json").read_bytes()))
    assert len(report["starts"]) == 7
    for key, case in settle.cases(settle.ROOT).items():
        a, b = case["seals"]
        assert (a["receiver"], b["receiver"]) == (
            0,
            1279 if key.startswith("L3") else 319,
        )
        assert a["active_sha256"] == b["active_sha256"]
        assert a["last_repair"] == b["last_repair"] == case["writes"]
        rows = report["reports"][key]
        assert len({(r["t"], r["j"]) for r in rows}) == len(rows)
    for level, count in (("L3", 115), ("L2", 153)):
        rows = [
            r for k, rr in report["reports"].items() if k.startswith(level) for r in rr
        ]
        panel = report["panels"][level]
        main = panel["primary"]
        assert len(rows) == main["n"] == count
        assert main["max_error"] <= 1e-7
        assert panel["above"] == dict(
            stopped=True, hidden=level == "L2", half=level == "L2"
        )

        # Independent check of the adverse padding on observed signs.
        def chance(key):
            return np.array([r[key] if r["sign"] == 1 else 1 - r[key] for r in rows])

        for key in ("hidden", "stopped", "half"):
            llr = np.log(chance("p") - 1e-7).sum() - np.log(chance(key) + 1e-7).sum()
            assert main["logs"][key] == pytest.approx(llr, abs=1e-11)
        # Multiply Bernoulli polynomials and check both inclusive tails.
        pmf = np.ones(1)
        for row in rows:
            pmf = np.convolve(pmf, [1 - row["p"], row["p"]])
        n = sum(r["sign"] == 1 for r in rows)
        tail = min(1, 2 * pmf[: n + 1].sum(), 2 * pmf[n:].sum())
        assert 0.005 < main["tails"][0] <= tail <= main["tails"][1]


def _started_single(words, lab, j, slot):
    """Follow the other hand backwards to the beginning of this write.

    If it entered as a discrepancy, the apparent single at the appointment
    is the neutral tail of another release and shares that opening.
    """
    while slot:
        slot -= 1
        word = int(words[j, slot])
        a, b, x = (word // m % 3 for m in (27, 9, 3))
        if a + b in (1, 3) and a != x:
            other = int(lab[j, slot])
            (slot,) = np.flatnonzero(lab[other] == j)
            j = other
    return words[j, 0] // 27 == 1


def test_hidden_contacts_never_shared_even_with_unselected_releases():
    shared = rejected = unselected = markers = 0
    for key in settle.cases(settle.ROOT):
        info, tape, _ = settle.read(key)
        lab = tape["lab"]
        words = read.sphere._codes(info).reshape(len(info["faces"]), -1, 3)
        rows = read.select(info, lab)
        uses = Counter((t, e) for r in rows for t, e, *_ in r["events"])
        shared += sum(n == 2 for n in uses.values())
        for r in rows:
            local = {r["j"], *info["neighbors"][r["j"]]}
            eligible = []
            for t, e, i, j, _, back, word, _ in r["events"]:
                if not 1 < t < r["t"] or {i, j} & local or word // 9 % 3 != 1:
                    continue
                if _started_single(words[:, t - 1], lab[t - 1], j, back):
                    assert uses[t, e] == 1
                    eligible.append((t, e))
                else:
                    rejected += 1
                    unselected += uses[t, e] == 1
            assert eligible == r["markers"]
            markers += len(eligible)
    assert (shared, rejected, unselected, markers) == (204, 25, 19, 4067)


@pytest.mark.parametrize("key", ["L3-1553001", "L2-1552001"])
def test_no_reports_past_release_needed(key):
    info, tape, _ = settle.read(key)
    early = [r for r in read.select(info, tape["lab"]) if r["t"] <= 6]
    assert early
    # Discard all suffix words, reports and final counts. Withhold every sign.
    header, short = window.through(info, tape, 6)
    rows = read.select(header, short["lab"])
    assert rows == early
    for forecast in (read.predictions, audit.forecast):
        _compare(forecast(header, short, rows), forecast(info, tape, early))
    _compare(read.predictions(header, short, rows), audit.forecast(header, short, rows))


def test_hidden_magnitude_by_direct_integration():
    info, tape, _ = settle.read("L2-1552001")
    rows = read.select(info, tape["lab"])
    (k,) = [i for i, r in enumerate(rows) if len(r["markers"]) == 1]
    ((t, e),) = rows[k]["markers"]
    ref = read.predictions(info, tape, rows)
    a, b = tape["lo"][t - 1, e], tape["hi"][t - 1, e]

    def replace(angle):
        # Calibration control only. Preserve the mean and sign of the offer.
        z = np.sign(a - b) * np.sqrt(3) * angle
        tape["lo"][t - 1, e] = (a + b) / 2 + z
        tape["hi"][t - 1, e] = (a + b) / 2 - z

    replace(abs(a - b) / (4 * np.sqrt(3)))
    for forecast in (read.predictions, audit.forecast):
        changed = forecast(info, tape, rows)
        assert abs(changed[k]["p"] - ref[k]["p"]) > 0.05
        assert changed[k]["hidden"] == pytest.approx(ref[k]["hidden"], abs=1e-12)
        _compare(changed[:k] + changed[k + 1 :], ref[:k] + ref[k + 1 :])
    # Re-evaluate the nominal hand, averaging its probability over |N(0,1)|.
    # The omitted tail above 10 is below 2e-23.
    nodes, weights = np.polynomial.legendre.leggauss(48)
    integral = 0
    for x, w in zip(5 * (nodes + 1), 5 * weights, strict=True):
        replace(x)
        p = audit.forecast(info, tape, [rows[k]])[0]["p"]
        integral += w * np.sqrt(2 / np.pi) * np.exp(-x * x / 2) * p
    assert integral == pytest.approx(ref[k]["hidden"], abs=1e-11)


def test_corrupt_exposures_movements_and_missing_sign():
    info, tape, signs = settle.read("L2-1552001")
    rows = read.select(info, tape["lab"])
    neutral = next(r for r in rows if r["cancel"][2] != r["j"])
    assert neutral["t"] not in neutral["movement"]
    moving = next(r for r in rows if r["t"] in r["movement"])
    for row in (neutral, moving):
        altered = sorted(set(row["movement"]) ^ {row["t"]})
        with pytest.raises(ValueError, match="movement"):
            audit.forecast(info, tape, [dict(row, movement=altered)])
    with pytest.raises(ValueError, match="remote contacts"):
        audit.forecast(info, tape, [dict(moving, markers=[])])
    signs[moving["t"] - 1, moving["j"]] = 0
    with pytest.raises(ValueError, match="missing sign"):
        read.extract(info, tape, signs)
