"""Checks independent of the spatial reader and of priority as elapsed time."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import log, pi, sqrt

import numpy as np
import pytest

from . import contact_walk as walk
from . import (
    flight,
    free_encounters,
    meeting_source,
    meetings,
    visit_clock,
    walk_polarization,
)
from .test_motion import same, saved


def test_clock_and_its_controls():
    data = visit_clock.run()
    same(data, saved("visit_clock"))
    assert len(data["pre_visit"]) == 12
    assert all(v == ["5/7", "1/7", "1/7"] for v in data["pre_visit"].values())
    assert all(
        abs(u - pi / (2 * log(3))) < 1e-12 for u in data["local_intervals"].values()
    )
    assert len(data["local_intervals"]) == 12
    for row in data["trials"]:
        w = row["zero_fraction"]
        assert abs(row["odd"] - 1 / 7) < 1e-12
        assert row["held_error"] < 1e-12
        assert row["one_holder_departure"] < 1e-12
        assert abs(row["inversion_gain"] - 2.5) < 1e-12
        assert abs(row["equal_zero_minus_positive"] - 4 * (2 * w - 1) / 105) < 1e-12
        assert abs(row["departure"] ** 2 - 16 * (2 * w - 1) ** 2 / (49 * 30)) < 1e-12
        if w != 0.5:
            with pytest.raises(ValueError):
                visit_clock.read_times(row["paired_filters"], data["phase_checks"])
    # The measured effect at every active pair, with no gap fitting.
    rho, _, _ = visit_clock.infer(np.array(data["trials"][1]["paired_filters"]))
    p, u = np.linalg.eigh(rho)
    assert np.max(abs(p - np.array([1 / 21] * 3 + [1 / 7] * 6))) < 1e-12
    tau = data["local_intervals"]["CD"]
    matrix = (u * np.exp(1j * tau * np.log(p / p[-1]))) @ u.conj().T
    assert abs(matrix - (visit_clock.EVEN - 1j * visit_clock.ODD)).max() < 1e-12


def test_twelve_terminal_filters_and_private_answer():
    raw = walk_polarization.run()
    same(raw, saved("walk_polarization"))
    p = flight.spectrum()
    predicted = np.einsum("aij,bji->ab", p, p - p.conj()).real
    for row in raw["terminal"].values():
        rates = walk.filters(row)
        assert abs(rates[0] - rates[1] - predicted).max() < 1e-12
    assert (
        abs(sum(np.array(t["arrival"]) for t in raw["terminal"].values()) - 1).max()
        < 1e-12
    )
    assert (
        np.max(abs(np.array(raw["watched_G"]) - raw["terminal"]["G"]["joint"])) < 1e-12
    )
    assert max(abs(v - 1 / 16) for v in raw["superposition_at_G"]) < 1e-12
    assert max(abs(v - 1 / 32) for v in raw["label_copied_at_G"]) < 1e-12


def test_independent_displacements_and_radii():
    data = walk.run()
    same(data, saved("contact_walk"))
    first, second = data["runs"].values()
    assert [row["histories"] for row in (first, second)] == [28, 108]
    assert [row["with_crossing"] for row in (first, second)] == [21, 101]
    assert [row["noncoplanar"] for row in (first, second)] == [1, 14]
    assert data["max_held_displacement_error"] < 1e-11
    for row in (first, second):
        assert max(row["max_position_clock_velocity_errors"]) < 1e-11
        assert row["ambiguous_BD"] == 5 and row["ambiguous_ACEFG"] == 2
    demo = data["walk"]
    assert demo["conditional_probability"] == "1/16"
    assert demo["track"] == "BCDDG"
    assert max(abs(np.diff(demo["contact_times"]) - pi / (2 * log(3)))) < 1e-12
    c = 1 / sqrt(5)
    assert abs(demo["net_range"] - sqrt(3 + 2 * c)) < 1e-11
    assert abs(demo["determinant"] - (1 + c) ** 2 * (1 - 2 * c)) < 1e-11
    for name in ("first", "second"):
        v = np.array(demo[name + "_velocities"])
        assert np.linalg.norm(v[2]) < 1e-14
        assert (
            np.max(abs(np.linalg.norm(v[[0, 1, 3]], axis=1) - 2 * log(3) / pi)) < 1e-11
        )
    # The room in the position reports for a two-dimensional fit.
    assert np.linalg.eigvalsh(demo["crossing_gram"])[0] > 0.105


def test_launch_is_unnecessary_for_movers_and_blank_records_are_retained():
    rec = visit_clock.read()
    order = walk.programme(rec)
    for cycle, label in enumerate(("one", "two"), 1):
        for i in (1, 2):
            seen = defaultdict(list)
            for start, entries in rec[label].items():
                for event in entries:
                    seen[tuple(event[i].items())].append(start)
            for receipt, starts in seen.items():
                bank = dict(receipt)
                assert set(walk.infer_launch(order, bank)) == set(starts)
                if len(starts) > 1:
                    assert all(set(s) == {"0"} for s in bank.values())
                    assert len(starts) == (2 if i == 1 else 5)
                else:
                    h = walk.follow(order, bank, starts[0], cycle)
                    assert len(h) > 0
    # Alter one redundant endpoint. The receiver rejects that report.
    _, ace, bd = next(e for e in rec["one"]["B"] if e[1]["G"] == "01")
    with pytest.raises(AssertionError):
        walk.follow(order, ace | {"E": "11"}, "B", 1)
    assert walk.follow(order, bd, "B", 1)[-1][1] == "G"


def test_compatible_orders_and_monitored_trial_probabilities():
    rec = visit_clock.read()
    order = walk.programme(rec)
    # Exact active measurement in every linear extension of the visit
    # order. No simultaneous clock index, and no generator of log strings
    # shared with the Collider.
    edges = [a + b for a in order for b in order[a] if a < b]
    allowed = []
    for perm in permutations(edges):
        if all(
            "".join(e.replace(k, "") for e in perm if k in e) == order[k] for k in order
        ):
            allowed.append(perm)
    assert len(allowed) > 1
    for cycles, label in enumerate(("one", "two"), 1):
        for start in walk.NAMES:
            observed = {
                tuple(sorted((a | b).items())): F(1, den)
                for den, a, b in rec[label][start]
            }
            for perm in allowed:
                result = {}
                for s in [e for e in observed]:
                    live = {k: int(k == start) for k in order}
                    local = dict(s)
                    cursors = dict.fromkeys(order, 0)
                    prob = F(1)
                    for a, b in perm * cycles:
                        active = live[a] + live[b]
                        if active:
                            prob /= 2
                        for k in (a, b):
                            cursors[k] += 1
                            live[k] = int(local[k][cursors[k]])
                        assert live[a] + live[b] == active
                    result[s] = prob
                assert result == observed and sum(result.values()) == 1


def test_active_phase_predicts_uninterrupted_probabilities():
    r = free_encounters.run()
    same(r, saved("free_encounters"))
    assert [z["paths"] for z in r["stops"]] == [28, 35, 57, 87, 108]
    assert [z["discrepant_with_writes"] for z in r["stops"]] == [0, 4, 10, 17, 22]
    assert abs(r["phase_control"]["phase"] + pi / 4) < 1e-12
    assert (
        abs(
            np.array(r["phase_control"]["B_C_plus_minus"]) - np.array([1, 5, 1, 5]) / 16
        ).max()
        < 1e-12
    )
    assert r["stops"][-1]["drop_contact_phase_error"] > 0.249
    active = meeting_source.inspect(meeting_source.read())
    ids = meeting_source.FORK
    # Check all 245 against the registered Sector, including electric price.
    for first in range(7):
        machine, _, _ = meetings.bridge_trial(
            active, [1 + (i == first) for i in range(7)], ids, meeting_source.FORK_EDGES
        )
        order = [
            next(
                j
                for j, w in enumerate(machine.words)
                if w[machine.owners.index(k)] == 2
            )
            for k in ids
        ]
        transfer = np.eye(7)
        for n in range(1, 9):
            for k in machine.layers[(n - 1) % 4]:
                a, b = meeting_source.FORK_EDGES[k]
                transfer[:, a] = transfer[:, b] = (transfer[:, a] + transfer[:, b]) / 2
            if n < 4:
                continue
            row = r["stops"][n - 4]
            assert (256 * transfer[first] == row["watched_256"][first]).all()
            expected = abs(machine.evolve(n)[order]) ** 2
            assert abs(64 * expected - row["untouched_64"][first]).max() < 1e-10
            assert max(row["terminal_error"], row["team_error"]) < 1e-12


def test_error_budget_and_blind_alignment():
    data = saved("walk_polarization")
    e = 1e-6
    density_error = 12 * 2.5 * e
    gap_loss = -np.log1p(-7 * density_error) - np.log1p(-21 * density_error)
    width = (np.arcsin(2 * sqrt(2) * e) + pi / (2 * log(3)) * gap_loss) / (
        log(3) - gap_loss
    )
    assert width < 0.0011
    low = min(min(t["arrival"]) for t in data["terminal"].values())
    assert abs(low - 1 / 16) < 1e-12
    error = 3 * e / (low - e)
    assert 1 - 2 / sqrt(5) - 3 * error > 0.105
    program = saved("encounters")["local_program"]
    answers = [
        walk.responses(program, team, data["terminal"], pilot)
        for team, pilot in zip(walk.BANKS, walk.PILOTS, strict=True)
    ]
    # Hide the direction of each held-out link completely when fitting.
    a, b = [
        np.array([walk.direction(k, z) for k in ("AB", "DE", "BF")]) for z in answers
    ]
    q = np.linalg.solve(a, b)
    offset = -a[0] @ q
    seen = saved("contact_walk")
    np.testing.assert_allclose(q, seen["rotation_or_reflection"], rtol=0, atol=1e-12)
    np.testing.assert_allclose(offset, seen["translation"], rtol=0, atol=1e-12)
