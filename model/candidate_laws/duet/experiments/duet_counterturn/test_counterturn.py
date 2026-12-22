"""Observer, law, controls and archive regression tests for Duet Counterturn."""

from collections import Counter
import gzip

import numpy as np
import pytest

from ... import candidate as duet
from ...quantum.instrument import Branch, event
from . import release, reader, score, bounds, waits, certificate, source, rest, away


@pytest.mark.parametrize("waits_run", [False, True])
def test_two_terminal_detectors_and_complete_stops(waits_run):
    data = reader.read(waits_run)
    copies = release.WAIT_COPIES if waits_run else release.COPIES
    panel = release.WAIT_PANELS if waits_run else release.PANELS
    assert len(data.ticks) == copies * len(panel)
    assert (data.at_home <= data.ticks).all() and (data.ticks <= data.questions).all()
    assert (data.away_waits <= data.questions - data.ticks).all()
    assert not data.away_waits[data.moves == 0].any()
    step = (3 + np.arange(4) / 2 - duet.GAMMA) * duet.BETA
    for changed in (0, 1):
        p = data.predict(data.phase(step * changed))
        for i, (a, b, _) in enumerate(panel):
            start = i * copies
            travel = np.argmax(data.moves[start : start + copies].sum(axis=1))
            for j in (start, start + int(travel)):
                direct = []
                record = release.one(j, changed, direct, waits_run)
                _, _, _, tags, end = reader.read_one(record, 0, (a, b))
                assert end == len(record)
                np.testing.assert_array_equal(tags, data.tags[changed, j])
                np.testing.assert_allclose(
                    p[j], direct[::-1] if a < b else direct, rtol=0, atol=2e-12
                )


@pytest.mark.parametrize(
    "followup,counts,gains",
    [
        (False, (916, 313, 478), (326.34846, 1.45141, 0.93821, -0.85116)),
        (True, (172, 80, 127), (47.37169, 22.60674, 3.58730, 12.45236)),
    ],
)
def test_clock_away_from_home(followup, counts, gains):
    r = away.compare(followup)
    assert (r["moving"], r["exposed"], r["away_waits"]) == counts
    models = ("frozen", "all_questions", "away_questions", "home_questions")
    assert [r[k] for k in models] == pytest.approx(gains, abs=1e-5, rel=0)


def test_native_calibration_and_held_forecasts():
    book = reader.read()
    report = score.forecast(book)
    assert report["events"] == 405452
    assert report["calibration"]["n"] == [23866, 5964]
    assert report["calibration"]["k"] == [23319, 5649]
    assert report["coverage"] == [58146, 18981, 1200, 61]
    assert report["sign_moves"] == [2794, 1292]
    assert [r["observed"] for r in report["panels"]] == [
        [777, 701],
        [754, 823],
        [885, 814],
    ]
    assert min(report["tilt_gain_by_sign"]) > 900
    assert report["unchanged_advantage"] > 1700
    assert 341 < report["gain"]["constant"] < 342
    assert 326 < report["gain"]["frozen"] < 327
    assert -1 < report["gain"]["questions"] < 0
    assert -6 < report["gain"]["designed"] < -5


def test_reconstructed_region_and_the_unresolved_first_control():
    report = bounds.diagnose(reader.read())
    assert report["constant"][2] is None and report["home_only"][2] is None
    assert report["every_question"][2] is not None
    (a, b), (c, d) = report["phase"][2]
    assert 0.021 < a < (3 - duet.GAMMA) / 16 < b < 0.027
    assert 0.024 < c < 1 / 32 < d < 0.038


def test_second_release_waits_and_control():
    report = waits.report()
    assert report["followup"]["events"] == 252536
    assert report["followup"]["question_region"][2] is None
    assert report["followup"]["approval_region"][2] is not None
    assert 178 < report["followup"]["same_rates_gain"] < 179
    assert 37.58 < report["matched"]["gain"] < 37.60
    assert -66.52 < report["control"]["gain"] < -66.50
    assert report["matched"]["groups"] == 118
    assert [r["used"] for r in report["matched"]["results"]] == [1614, 1654]
    checks = certificate.verify()
    assert [r[0] for r in checks[2:]] == [844, 1614]
    assert rest.panel()[1][2] is None


def test_no_phase_on_wait_and_local_phase_on_partner_wait():
    sim = release.opening(0, True)
    h = sim.hands[0].copy()
    op = event(sim, [0, 1], 0)
    sim.compare(op, Branch((1, 0)))
    np.testing.assert_allclose(h, sim.hands[0], rtol=0, atol=2e-13)
    expected = abs(np.sin((3.5 - duet.GAMMA) / 16))
    sim.compare(op, Branch((0, 1)))
    assert abs(sim.hands[0, 3]) == pytest.approx(expected, abs=1e-13)
    assert np.array_equal(sim.load, sim.initial)
    assert not sim.electric.any()
    sim.check()


def test_price_parser_rejects_bad_marks():
    raw = gzip.decompress(release.FILES[1].read_bytes())
    with pytest.raises(ValueError):
        reader.read_one(bytes([255]) + raw[1:], 0, (0, 1))
    with pytest.raises(ValueError):
        reader.read_one(raw[:5], 0, (0, 1))


def test_remote_source_and_contact_sensitivity():
    near, far = [source.prepare(e) for e in (source.NEAR, source.FAR)]
    assert Counter(h for h, _ in near[2]) == Counter(h for h, _ in far[2])
    assert np.sum((near[0].electric - far[0].electric) ** 2) == 2
    for index in (0, 13):
        assert source.match(index) == release.one(3 * release.COPIES + index, True)
    a = source.sensitivity(source.NEAR)
    b = source.sensitivity(source.FAR)
    c = source.sensitivity(source.CONTACT)
    assert a[:2] == b[:2] and abs(a[2] - b[2]) < 1e-12
    assert a[0] == "insufficient_reserve" and c[0] == "odd"
    assert abs(a[2] - c[2]) > 0.001


def test_source_placements():
    from . import placements

    result = placements.audit()
    assert result["same_as_blank"] == 42 and len(result["visible"]) == 8
    assert result["approval"] == pytest.approx(0.9533761508115)
    for panel in result["preparations"].values():
        assert panel["contacts"] == 40 and panel["witnesses"] == 408
        low, high = panel["preparation_range"]
        assert 0.044 < low < high < 0.061
