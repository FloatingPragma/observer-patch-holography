"""Cross-check the field-energy differences against outward readings and virtual cuts."""

from fractions import Fraction as Q
import json
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.work_front import measure as m


@pytest.fixture(scope="module")
def records():
    data = m.measure()
    assert json.loads(json.dumps(data, default=str)) == json.loads(
        (m.HERE / "readings.json").read_bytes()
    )
    return data


def test_individual_signed_prices_and_stage(records):
    idle = records["pulses"][0]["bills"]
    front = records["pulses"][-1]["bills"]
    assert [b["minus_blank"] for b in front] == [
        [0] * 3,
        [Q(1, 156), -Q(1, 144), Q(1, 1872)],
        [0] * 3,
        [Q(1, 648), Q(1, 162), -Q(5, 648)],
    ]
    assert front[-1]["work"] == [Q(43, 972), -Q(43, 1944), Q(11, 1944)]
    for bill in (front[-1], idle[-1]):
        assert bill["work"][1] == -bill["stage_work"]
    # Charging each of the three visits for restaging would give a false shift.
    uncorrected = sum(front[-1]["minus_blank"]) + 3 * (
        front[-1]["stage_work"] - idle[-1]["stage_work"]
    )
    assert 18 * uncorrected == -Q(1, 3)


def test_different_gains_same_radiation(records):
    quiet, live = records["delivered_at_L"]
    assert quiet["bills"][0]["work"] == [Q(4, 9), Q(4, 9), -Q(4, 9)]
    for case in (quiet, live):
        assert all(
            b["cut"] == -4 and b["minus_undelivered_cut"] == -3 for b in case["bills"]
        )
    delta = [
        x - y
        for x, y in zip(
            live["bills"][1]["work"], quiet["bills"][1]["work"], strict=True
        )
    ]
    assert delta == [4 * w for w in records["pulses"][-1]["bills"][1]["minus_blank"]]


def test_other_reader_and_virtual_cut(records):
    _, cols, n, links, labels, initial, (a, b, _) = m.sample()
    for run in records["pulses"]:
        u, v = run["turns"]
        # Independent superposition and free replay. The terminal work
        # should reconstruct the midpoint of consecutive outward readings.
        opening = initial.copy()
        for turns, word in ((u, a), (v, b)):
            for e, z in m.flight.check_word(word, labels, links).items():
                opening[e] += turns * z
        emitted = [opening, *m.flight.pilot.direct(cols, n, opening, 2)]
        for (x, t), bill in zip(m.SCHEDULE, run["bills"], strict=True):
            readings = []
            for y in sorted(j for i, j in links if i == x):
                edge = tuple(sorted((x, y)))
                current = emitted[t].get(edge, 0)
                previous = emitted[max(0, t - 1)].get(edge, 0)
                midpoint = (current + previous) / 2
                readings.append(
                    (midpoint if x < y else -midpoint) - int((x, y) == m.STAGE)
                )
            assert readings == bill["thirds"]
    # Exercise the whole-cut identity directly with both signs and a
    # nontrivial union. This electric displacement is a mathematical probe.
    for e, b in m.propagate(cols, n, opening)[1:]:
        before = m.energy(cols, n, e, b)
        for sites in ({m.L}, {m.F}, {m.L, m.VIA}):
            cut = {
                (x, y): int(x in sites) - int(y in sites)
                for x, y in e
                if (x in sites) != (y in sites)
            }
            for d in (Q(-3), Q(2, 5)):
                shifted = e.copy()
                for t, s in cut.items():
                    shifted[t] += s * d
                price = m.energy(cols, n, shifted, b) - before
                assert 36 * price == len(cut) * d**2 + 2 * d * sum(
                    s * e[t] for t, s in cut.items()
                )
                # Add the same circulation and magnetic offsets to both arms.
                # Then add a longitudinal injection at just one boundary contact.
                mag = [m0 + Q(j + 1, 7) for j, m0 in enumerate(b)]
                base, test = e.copy(), shifted.copy()
                for j, col in enumerate(cols):
                    for t, s in col.items():
                        delta = Q((-1) ** j * s, j + 1)
                        base[t] += delta
                        test[t] += delta
                for injection in (0, -3):
                    t = min(cut)
                    base[t] += cut[t] * injection
                    test[t] += cut[t] * injection
                    cost = m.energy(cols, n, test, mag) - m.energy(cols, n, base, mag)
                    assert 36 * (cost - price) == 2 * d * injection
