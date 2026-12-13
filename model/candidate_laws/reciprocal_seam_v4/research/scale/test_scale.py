"""Does a writer change a reader's bridge price at fixed transfer spectrum?"""

import argparse
import json
from math import acos, cos, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS,
    repair_terms,
    swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_23.stationary_bridge import (
    acquire as pilot,
)
from model.candidate_laws.reciprocal_seam_v4.dynamics import Sector

LINK = (100, 103)
HORIZON = 64
RATES = (0.5, 1.4, 1.44, 3.0)
SPHERE = "61bfc1810eefd91ab2fdd49aaba7e90a5ba15c5ad3598ba4e42c86052848d130"


def _price(word, write):
    # The neutral upper at 120 avoids an earlier strict 100–120 opening.
    stock = {100: word[0], 103: word[1], 101: 1, 102: 5, 120: 4, 152: 1}
    field = CHARGE_THIRDS[word[0]] + 1

    def exchange(a, b):
        nonlocal field
        t = swap_term(stock[a], stock[b], field if (a, b) == LINK else 0)
        stock[a], stock[b] = t.left, t.right
        if (a, b) == LINK:
            field = t.flux

    if write:
        for edge in [(101, 103), LINK, (100, 120), LINK, (101, 103)]:
            exchange(*edge)
        assert (stock[101], stock[120]) == (4, 1)
    assert (stock[100], stock[103]) == word
    exchange(102, 103)
    exchange(152, 100)
    before = field
    exchange(*LINK)
    return before, (field**2 - before**2) / 18


def _source(mounted):
    # Reuse only the chart. The writer parking seat carries an upper.
    # Its three-word temporal echo and stationarity filter are absent.
    assert pilot.digest(pilot.ARCHIVE) == SPHERE
    if mounted:
        assert pilot.digest(pilot.MANIFEST) == pilot.HASH
        manifest = json.loads(pilot.MANIFEST.read_bytes())
        assert manifest["release"] == "20261203-electric-seams-v1"
        assert manifest["files"]["level3/" + pilot.NAME]["sha256"] == SPHERE
    contact = next(v for v in pilot.contacts() if v[:2] == LINK)
    assert contact[2:5] == ([120, 152], [101, 102], 6)
    assert contact[5][:4] == list(range(4))
    with np.load(pilot.ARCHIVE, allow_pickle=False) as archive:
        ports = archive["neighbors"][100].tolist()
        ranks = archive["primary_rows"][100, 8:14].copy().view("<u2")
        assert (ranks[ports.index(120)], ranks[ports.index(103)]) == (13, 24)
    assert all(t.collar is None for t in repair_terms(6, 4))
    assert sum(CHARGE_THIRDS[i] for i in [6, 0, 5] + [1] * 6) == 0
    bills = []
    sectors = []
    for y in (0, 1):
        sector = Sector((LINK,), {100: 5, 103: 4}, (-2 + y,))
        assert sector.words == ((5, 4), (4, 5))
        field = np.array([e[0] for e in sector.fluxes])
        observed, prices = np.array([_price(w, y) for w in sector.words]).T
        assert np.array_equal(field, observed)
        # Independent check of the signed meter. Its booked exchange
        # replaces an inside colour by a lower and changes E by -4.
        np.testing.assert_allclose(prices, ((field - 4) ** 2 - field**2) / 18)
        sectors.append(sector)
        bills.append(prices)
    arms = []
    for coin in (0, 1):
        a = np.zeros(2)
        for term in repair_terms(6, 0, -2):
            if term.collar[0] == coin:
                i = sectors[0].words.index((term.left, term.right))
                assert term.flux == sectors[0].fluxes[i][0]
                a[i] = float(term.amplitude)
        assert a @ a == 0.5
        arms.append(a * sqrt(2))
    assert np.array_equal(*arms)
    return sectors, bills, arms[0]


def _prepare(cell, arm, cosine):
    # Random starting age, retaining every arm. This makes the source
    # stationary before the writer, so a later start cannot bias it.
    h = 1 / (2 - 2 * cosine)
    weights = [h, 1 - 2 * h, h]
    assert min(weights) >= 0
    return [(p, cell.evolve(j, arm)) for j, p in enumerate(weights)]


def _terminal(cells, bills, bank, age, write):
    mean = 0
    for p, initial in bank:
        live = cells[0].evolve(HORIZON - age, initial)
        # One booked transposition or none. Both central stocks return
        # to their holders. The exterior and its field shift together.
        result = cells[write].distribution(age, live)
        mean += p * sum(
            w * result[q] for w, q in zip(bills[write], cells[write].words, strict=True)
        )
    return mean


def run(mounted=False):
    cells, bills, strict = _source(mounted)
    # Sharp launches calibrate the clock without either reader price.
    jumps = np.array([[c.distribution(n)[(4, 5)] for n in range(1, 4)] for c in cells])
    np.testing.assert_allclose(*jumps, atol=1e-13, rtol=0)
    p1, p2, p3 = jumps[0]
    C = p2 / (2 * p1) - 1
    theta = acos(C)
    assert abs(p3 - p1 * (1 + 2 * C) ** 2) < 1e-12
    fraction = 2 * p1 / (1 - C)
    bank = _prepare(cells[0], strict, C)
    # Independent signed position comparison on undisturbed copies.
    z = sum(w * (1 - 2 * abs(v[1]) ** 2) for w, v in bank)
    excess = 3 * z * fraction
    half = sqrt(2 - 2 * C)
    direct = bills[1][0] - bills[0][0]
    assert abs(direct + 4 / 9) < 1e-13

    def read(ensemble, y):
        return np.array(
            [_terminal(cells, bills, ensemble, k, y) for k in range(HORIZON + 1)]
        )

    idle = read(bank, 0)
    near = read(bank, 1)
    active = (near - idle) / direct
    assert np.ptp(idle) < 1e-12
    np.testing.assert_allclose(
        active,
        1 + excess * (1 - np.cos(theta * np.arange(HORIZON + 1))),
        atol=1e-12,
        rtol=0,
    )
    # A copied location and a reversed birth sign leave sharp oscillations
    # unchanged. Every outgoing address contributes to each price.
    copied = [(0.5, e) for e in np.eye(2)]
    reversed_arm = _prepare(cells[0], strict * [1, -1], C)
    for ensemble, expected in ((copied, 1), (reversed_arm, 2 - active)):
        gain = (read(ensemble, 1) - read(ensemble, 0)) / direct
        np.testing.assert_allclose(gain, expected, atol=1e-12, rtol=0)
    # These two physical activation distributions have different means
    # but the same Fourier coefficient at the measured charged line.
    pattern = np.array([p for p, _ in bank])
    packets = np.array([pattern @ active[j : j + 3] for j in (0, 1)])
    assert np.max(abs(packets - (1 + excess))) < 1e-12
    # A nonlinear detector supplies a second harmonic. Multiplying the
    # deviations on independent replicas with the same activation age
    # gives this expectation without squaring a noisy single reading.
    altered = active + (active - 1) ** 2
    false = [pattern @ altered[j : j + 3] for j in (0, 1)]
    assert false[0] - false[1] > 0.0028
    rows = []
    for rate in RATES:
        r = 1 / (1 + rate)
        weights = (1 - r) * r ** np.arange(HORIZON + 1)
        weights[-1] += r ** (HORIZON + 1)
        raw = float(weights @ active)
        response = (2 + rate) * (1 - C) / (rate**2 + 2 * (1 - C) * (1 + rate))
        expected = 1 + excess * response
        assert abs(raw - expected) < 2 * excess * r ** (HORIZON + 1) + 1e-12
        assert (raw > 1 + excess / 2) == (rate < half)
        rows.append([rate, raw, expected])
    return dict(
        jumps=jumps[0].tolist(),
        angle=theta,
        stationary_imbalance=z,
        excess=excess,
        half=half,
        direct=direct,
        same_line=packets.tolist(),
        changed_meter=list(map(float, false)),
        rows=rows,
        first_five_prices=near[:5].tolist(),
        idle=float(idle[0]),
        one_count=float(active[1]),
        same_mean=float((3 * active[0] + active[4]) / 4),
    )


def test_isospectral_work():
    readings = run()
    assert 1.4 < readings["half"] < 1.44
    assert readings["one_count"] - readings["same_mean"] > 0.05
    assert abs(readings["same_mean"] - 1) < 1e-7


def test_scale_cannot_identify_a_line_from_one_summary():
    # Same sharp beat in both charge sectors follows for all waits.
    # Its measured eigenphase difference fixes both switched responses.
    for cell in _source(False)[0]:
        w = np.hypot(np.pi / 4, 1 / 72)
        for n in (1, 2, 4, 13, 64):
            p = cell.distribution(n)[(4, 5)]
            assert abs(p - (np.pi / 4 / w) ** 2 * (1 - cos(2 * w * n)) / 2) < 1e-12


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--mounted", action="store_true")
    print(json.dumps(run(cli.parse_args().mounted), indent=2))
