import json

from model.candidate_laws.reciprocal_seam.electric import ElectricField, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.energy_exchange.multiface_echo import (
    WIRES, controls, forward, geometry, run, unit_current,
)


def test_common_history_and_changing_drives_preserve_the_residue():
    wire = json.loads(WIRES.read_text())
    edges, faces, sites, divergence, boundary = geometry(wire)
    charged, _ = controls(wire, edges, sites, divergence)
    start = faces[0].index(wire["source"]["a"])
    prefix = [2, -1, 0]
    for moves_a, moves_b in (([1, 0, -1, 2, 0], [-2, 2, -1, 2, 1]),
                             ([1, 1, -2, 0, 0], [0, -1, 0, 1, 0])):
        # The first branch difference in the two cases is 3 or 1 at the rim.
        words = [forward(prefix + moves, start, edges, faces, boundary, charged)[1]
                 for moves in (moves_a, moves_b)]
        home = (start + sum(prefix)) % len(faces[0])
        first = unit_current(edges, faces[0], home, moves_b[0]) - unit_current(edges, faces[0], home, moves_a[0])
        residue = boundary.T * first
        gram = boundary.T * boundary
        assert words[0][:len(prefix)] == words[1][:len(prefix)]
        for t, (a, b) in enumerate(zip(words[0][len(prefix):], words[1][len(prefix):], strict=True)):
            scaled = 9**t * (a[1] - b[1])
            assert all(x.is_Integer and x % 9 == 0 for x in scaled - residue)
            assert any(x % 9 for x in scaled)
            residue = -gram * residue


def test_retrace_inside_one_tick_accrues_no_magnetic_witness():
    # This two-hop itinerary changes direction before the field step.
    # It lies outside the signed-travel class of the residue theorem.
    wire = json.loads(WIRES.read_text())
    edges, faces, sites, divergence, _ = geometry(wire)
    (stocks, electric), _ = controls(wire, edges, sites, divergence)
    origin = stocks.copy()
    initial = dict(zip(edges, electric, strict=True))
    field, idle = [ElectricField(edges, initial, faces=faces) for _ in range(2)]
    a = wire["source"]["a"]
    b = faces[0][(faces[0].index(a) + 1) % len(faces[0])]
    for x, y in ((a, b), (b, a)):
        term = swap_term(stocks[x], stocks[y], field.read(x, y))
        field.apply_term(x, y, term)
        stocks[x], stocks[y] = term.left, term.right
    assert stocks == origin
    assert [field.read(*e) for e in edges] == list(electric)
    for _ in range(3):
        field.step()
        idle.step()
        assert [field.read(*e) for e in edges] == [idle.read(*e) for e in edges]


def test_neighbor_opens_a_record_with_both_calendars():
    data = run()
    for row in data["calendars_from_rank20_echo_on_rank49_rim"]:
        assert row["single_face"]["different_electric_readings"] == 0
        assert row["two_faces"]["different_electric_readings"] == 11
        assert row["three_faces"]["different_electric_readings"] == 16
        assert row["neutral"]["different_electric_readings"] == 0
    for field in data["all_finite_durations"].values():
        assert field["ordered_first_move_cases"] == 120
