"""Direct charged and packed word evolutions and the finite pulse audit."""

from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm, schur

from ....dynamics import Sector
from ....runner import check
from . import displacement as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def pulses(field, rate, across):
    """Include the isolated donor in the word. Keep the two returns coherent."""
    edges = [(j, j+1) for j in range(8)]
    labels = dict(enumerate([5]+[4, 0]*4))
    sector = Sector(edges, labels, [-3-field, field]*4)
    words = np.array(sector.words)
    assert words.shape == (630, 9)
    start = sector.launch()
    for j in (1, 3, 5, 7):
        start = (start-start[sector.swaps[j]])/np.sqrt(2)
    if across:
        # Route each even member to the first half, its mate to the second.
        live = list(range(8))
        for i, target in enumerate((0, 2, 4, 6, 1, 3, 5, 7)):
            for k in range(live.index(target), i, -1):
                start = start[sector.swaps[k]]
                live[k-1], live[k] = live[k], live[k-1]
    p = np.flatnonzero(words[:, 0] == 5)
    c = np.flatnonzero(words[:, 0] != 5)
    assert (len(p), len(c)) == (70, 560)
    join = (sector.swaps[0, c, None] == p).astype(float)
    cross = np.outer(start[sector.swaps[0]][c], start[p])
    assert np.linalg.norm(cross) > .99999
    charge = np.argmax(words[c, 1:] == 5, axis=1)
    cost = sector.electric-sector.electric[0]
    operators = []
    for group in ([1, 3, 5, 7], [2, 4, 6]):
        h = sum(np.eye(630)-np.eye(630)[sector.swaps[j]] for j in group)
        operators.append(rate*h+np.diag(cost))
    assert np.max(abs(operators[0][np.ix_(p, c)])) == 0

    def turn(arm):
        a, b = [expm(-1j*h[np.ix_(arm, arm)]) for h in operators]
        tri, basis = schur(b@a, output="complex")
        return b@a, tri.diagonal(), basis

    live, x, v = turn(c)
    back, y, w = turn(p)

    def delay(matrix, centre, bits, reverse=False):
        ratio = x[:, None]*y.conj()*np.exp(1j*centre)
        # A uniform delay consists of independent fair binary choices.
        result = v.conj().T @ matrix @ w
        for _ in range(bits):
            factor = ((1+ratio)/2)**16
            result *= factor.conj() if reverse else factor
            ratio = ratio**2
        return v @ result @ w.conj().T

    odd = np.zeros((len(c), 3), int)
    lookup = {tuple(word): j for j, word in enumerate(words[c])}
    for i, word in enumerate(words[c]):
        j = charge[i]
        for col, target in enumerate((j ^ 1, j+(1 if j < 4 else -1), 4 if j < 4 else 3)):
            other = word.copy()
            other[0], other[1+target] = word[1+target], word[0]
            odd[i, col] = lookup[tuple(other)]
            assert np.array_equal(sector.fluxes[c[i]], sector.fluxes[c[odd[i, col]]])
    return join, cross, charge, odd, live, back, delay


def verify_rates(panel, changed=False):
    bits = 18 if panel["width"] == m.LONG else 14
    packed, start, x, flip, u, b, delay = pulses(panel["field"], np.pi/(8 if changed else 4), bits == 18)
    tune = panel["tune"]
    left = delay(packed, tune, bits, True)
    right = delay(start, tune, bits)

    def compare(value, data):
        assert abs(value-m.score(data)) < 1e-9

    if changed:
        compare(np.vdot(left, right), panel["half_exchange"])
        return
    record = panel["records"]
    phase = np.exp(.1j*(x//2))[:, None]
    for delta, rows in zip(panel["offsets"], record["transitions"], strict=True):
        v = delay(phase*right, tune+delta, 11)
        for rate in rows:
            compare(np.vdot(phase*left, v), rate)
            v = u @ v @ b.conj().T
    for stop in record["stops"]:
        t = stop["stop"]
        advance = np.linalg.matrix_power(u, t)
        undo = np.linalg.matrix_power(b.conj().T, t)
        compare(np.vdot(left, advance@right@undo), stop["blank"])
        masks = [np.where(x//2 >= j, 1, -1) for j in (1, 2, 3)] if t else [np.ones(len(x))]
        v = advance@(np.mean(masks, axis=0)[:, None]*right)@undo
        for j, (a, *odds) in enumerate(stop["sites"]):
            yes = (x == j)[:, None]*v
            compare(np.vdot(left, yes), a)
            for q, idx in zip(odds, flip.T, strict=True):
                compare(np.vdot(left, yes-yes[idx])/4, q)


def test_receipt_and_sweep_pulses():
    m.verify(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    surveys = {row["field"]: row for row in DATA["surveys"]}
    for panel in DATA["panels"]:
        measurements, theory = panel["reading"], panel["stationary"]
        check(m.decode(panel["records"]), measurements)
        assert abs(m.score(panel["half_exchange"])) < .001
        across = panel["width"] == m.LONG
        local = np.array(measurements["joint"])/np.array(measurements["charge"])[:, None]
        assert local[:, 2 if across else 0].min() > (.75 if across else .64)
        for key in ("charge", "joint"):
            np.testing.assert_allclose(measurements[key], theory[key], atol=2e-8, rtol=0)
        if across:
            answers = surveys[panel["field"]]
            assert abs(measurements["odd"][0]-answers["minima"][-1]["odd_limit"]) < 1e-6
            assert .52 < measurements["odd"][1] < .53
            assert measurements["odd"][2] > .80
            assert measurements["clock"] < -.108
        else:
            assert measurements["odd"][0] > .77
            assert abs(measurements["odd"][0]-surveys[panel["field"]]["maximum_odd"]) < 1e-6
            assert theory["overlap"] > .98
            assert measurements["clock"] > 0
        assert abs(measurements["clock"]-theory["incident"]) > .0001
        for result, other in zip(measurements["pulses"], theory["pulses"], strict=True):
            assert result["weight"] > .00046
            assert .9995 < result["weight"]/other["weight"] < 1.0001
            assert abs(result["phase"]-other["phase"]) < 2e-6
        assert (theory["pulses"][1]["incident"] > .2 if across else theory["pulses"][1]["incident"] < -.26)
        for answer in measurements["response"]:
            assert answer["half"][0] > 0 and answer["half"][1] > 0
            assert abs(answer["half"][1]-answer["fixed_label"][0]) > .003
        assert measurements["response"][3]["half"][3 if across else 1] > (.53 if across else .62)


@pytest.mark.parametrize("panel", DATA["panels"], ids=lambda p: f'{p["field"]}_{p["width"]}')
def test_full_630_words(panel):
    verify_rates(panel)
    verify_rates(panel, changed=True)


def test_dark_and_missing_records_fail():
    record = deepcopy(DATA["panels"][0]["records"])
    bad = deepcopy(record)
    bad["stops"][2]["sites"].pop()
    with pytest.raises(ValueError, match="Missing receiver"):
        m.decode(bad)
    bad = deepcopy(record)
    bad["transitions"][1][1] = [.5, .5]
    with pytest.raises(ValueError, match="No resolved pulse"):
        m.decode(bad)
    record["stops"][1]["blank"] = [.5, .5]
    with pytest.raises(ValueError, match="No isolated beat"):
        m.decode(record)


def test_replay_rejects_changed_detector_even_with_a_recomputed_reading():
    altered = deepcopy(DATA)
    row = altered["panels"][0]
    row["records"]["stops"][2]["sites"][3][1][0] += 1e-6
    with pytest.raises(ValueError, match="Reading changed"):
        m.verify(DATA, altered)
    row["reading"] = m.decode(row["records"])
    with pytest.raises(AssertionError):
        m.verify(DATA, altered)


def test_pulse_slope_by_direct_signed_kicks():
    """Test the inferred response on copies of each resolved line."""
    for row in DATA["panels"]:
        f = row["field"]
        fields = [f, -3-f]*5
        setup = m.releases(fields, [[2, 4, 6, 8], [3, 5, 7]], m.RATE, row["width"] == m.LONG)
        _, swaps, _, (b, *_), (w, v, _, u) = setup
        gap = abs(np.exp(1j*(w[:, None]-b-row["tune"]))-1)
        i, _ = np.unravel_index(gap.argmin(), gap.shape)
        x = np.arange(8)//2
        k = 1e-5
        trial = v[:, i, None]*np.exp(1j*np.outer(np.repeat(x, 14), [k, -k]))
        for result in row["reading"]["response"]:
            state = (np.linalg.matrix_power(u, result["stop"])@trial).reshape(8, 14, 2)
            rates = []
            for site, block in enumerate(state):
                probes = [block, *(op@block for op in m.readers(swaps, site))]
                rates.append([(np.linalg.norm(a[:, 0])**2-np.linalg.norm(a[:, 1])**2)/(2*k)
                              for a in probes])
            np.testing.assert_allclose(x@rates, result["shift"], atol=1e-6, rtol=0)
            np.testing.assert_allclose(np.sum(rates[4:], axis=0), result["half"], atol=1e-6, rtol=0)
            if row["width"] == m.LONG:
                assert abs(result["half"][3]-result["fixed_label"][2]) > .001
