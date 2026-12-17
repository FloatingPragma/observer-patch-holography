"""Check the actual entry conditions, timing alternatives and a disturbing control."""

import json
from itertools import combinations

import numpy as np
import pytest
from flint import arb, arb_mat, ctx

from . import fork as f
from . import fork_bounds as fb


def test_entry_is_at_each_homes_first_fork_contact():
    f.registration()
    rows = {r[0] + f.archive.BASE: r for r in json.loads(f.DATA.read_bytes())["rows"]}
    initial, entry, final = [], [], []
    for h in f.HOMES:
        row = rows[h]
        raw = bytes.fromhex(row[3])
        initial.append(raw[0])
        final.append(raw[1])
        entry.append(
            min(
                (rank, raw[4 + i] & 3)
                for i, (peer, rank) in enumerate(f.archive.links(row).items())
                if rank and peer + f.archive.BASE in f.HOMES
            )
        )
    assert initial == [0, 1, 0, 1, 2]
    assert entry == [(15, 0), (27, 0), (31, 0), (28, 0), (15, 2)]
    assert final == [0, 0, 0, 1, 1]
    # Forget the private collars. Incoming paired loads alone still leave B or D.
    cohort = f.law.primary((0, 0, 0, 0, 6), f.EDGES, (0,) * 4)
    mass = np.zeros(4)
    selected = set()
    tapes = {}
    for (word, fields, tape), amp in cohort.items():
        if fields[0]:
            assert word[f.E] == 4 and fields[0] == 3
            continue
        assert fields == (0,) * 4 and word[f.E] == 5
        place = word.index(4)
        assert tapes.setdefault(tape, place) == place
        mass[place] += abs(amp) ** 2
        if tuple(t[2:4] for t in tape) == ((2, 0), (1, 0), (1, 0), (0, 0)):
            selected.add(place)
    assert selected == {f.B, f.D}
    assert mass == pytest.approx(np.full(4, 1 / 8), abs=1e-14, rel=0)


def _responses(u, v):
    masks = (fb.mask(range(4)), fb.mask([f.E]))
    for i, j in combinations(range(1, 5), 2):
        yield (
            (i, j),
            arb_mat(
                [
                    fb.measure(b * (u ** (j - i)) * a * (u**i) * v)
                    for a in masks
                    for b in masks
                ]
            ),
        )


@pytest.mark.parametrize("q,label", [(-3, 5), (1, 1)])
def test_single_clock_and_shorter_lottery(q, label):
    with ctx.workprec(160):
        u, v = fb.inputs(q)
        m = dict(_responses(u, v))
        experiment = f.release(label)
        g = arb.pi() / 4
        w = (g * g + (arb(q * q) / 216) ** 2).sqrt()
        p = (g * w.sin() / w) ** 2
        s = 1 - p
        for (i, j), table in m.items():
            observed = f.sender(experiment, (i, j))
            for h in range(4):
                assert all(
                    abs(table[r, h] - float(observed[r, h])) < 1e-13 for r in range(4)
                )
                if i == 1:
                    assert abs(table[2, h] + table[3, h] - s) < 1e-28
                if j == i + 1:
                    assert abs(table[3, h] - s * (table[2, h] + table[3, h])) < 1e-28
                assert abs(m[1, 2][1, h] - p * p * s * s) < 1e-28
        adaptive = arb_mat(m[2, 3].tolist()[:2] + m[2, 4].tolist()[2:])
        lottery = (m[1, 3] + m[2, 3]) * arb("0.5")
        for responses, minimum, gain in (
            (m[2, 4], "0.00015", 67),
            (adaptive, "0.000074", 82),
            (lottery, "0.000010", 437),
        ):
            assert abs(responses.det()) > arb(minimum)
            assert all(sum(map(abs, r)) < gain for r in responses.inv().tolist())
        assert all(m[2, 4][2, h] + m[2, 4][3, h] < arb("0.375") for h in range(4))


def test_reading_e_changes_a_later_terminal_hit():
    with ctx.workprec(160):
        u, v = fb.inputs(-3)
        survive = fb.mask([f.E, f.A, f.B]) * u
        d = fb.mask([f.D]) * u
        w = survive * survive * v
        ordinary = sum(fb.measure(d * w)) / 4
        read = (
            sum(sum(fb.measure(d * a * w)) for a in (fb.mask(range(4)), fb.mask([f.E])))
            / 4
        )
        assert abs(ordinary - arb("0.066346435143")) < 1e-12
        assert abs(read - arb("0.089117845293")) < 1e-12
