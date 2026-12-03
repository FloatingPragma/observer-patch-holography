from collections import Counter
from dataclasses import replace
from fractions import Fraction

import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import ElectricField
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_07 import exchange_routes as study


def test_distinct_heralds_stocks_compensators_and_complements():
    chart = study.aperture()
    report = study.result()
    assert matches(study.HERE / "exchange-routes.json", report)
    assert set(study.RING) in [set(face) for face in chart.faces]
    assert chart.neighbors[study.RING[1]] == {study.RING[0], study.RING[2], study.SPUR}
    assert [row["archive_rank_receipts_outward"] for row in report["sources"]] == [(10, 24, 18, 0), (5, 24, 18, -3)]
    references = set(report["six_fixed_colour_references"])
    held = tuple(source["held_endpoint"] for source in report["sources"])
    assert len(set().union(*study.SOURCES)) == 4 and len(references) == 6
    assert not (references | set(held)) & (set(study.RING) | {study.SPUR})
    weights = Counter()
    for row in report["sharp_source_outcomes"]:
        weights[row["moving_ports"]] += Fraction(row["amplitude"])**2
    assert weights == dict.fromkeys(study.HERALDS, Fraction(1, 4))
    assert len({(row["moving_ports"], row["collars"]) for row in report["sharp_source_outcomes"]}) == 16
    for ports in study.HERALDS:
        stocks, field = study.prepare(chart, ports)
        assert tuple(stocks[p] for p in (study.RING[0], study.RING[2])) == ports
        assert tuple(stocks[p] for p in held) == tuple(9 - port for port in ports)
        assert all(stocks[p] == 1 for p in references)
        assert sum(v != 0 for v in stocks.values()) == 10
        assert field.enclosed(chart.sites) == 0
    assert [row["sharp_overlaps"] for row in report["both_measured_source_ports"]] == [
        [1]*6, [0]*6, [0]*6, [1, 0, 0, 0, 0, 0]]
    assert report["blank_sharp_overlaps"] == [1]*6


def test_reference_and_exchange_have_equal_gate_cost_and_distinct_origins():
    chart = study.aperture()
    stocks, field = study.prepare(chart)
    words = study.route_words()
    assert Counter(words["tree"]) == Counter(words["reference"])
    for name, word in words.items():
        arm = study.replay(chart, stocks, field, word, ticks=0)
        expected = (study.RING[0], study.RING[2]) if name == "reference" else (study.RING[2], study.RING[0])
        assert arm.destinations == expected
        assert set(arm.moving_origins) == {0, 1}
        assert arm.currents == (3,)*6
        assert arm.stocks == stocks
    assert all(c.marked_overlap == 0 for c in study.native_cases())
    assert all(c.sharp_overlap == int(c.schedule == "stopped" and c.name == "tree") for c in study.native_cases())


def test_complete_matched_clock_displacement_from_charged_impulses():
    chart = study.aperture()
    words = study.route_words()
    for case in study.native_cases():
        expected = ElectricField(chart.edges, faces=chart.faces)
        for exchange, reference in zip(words[case.name], words["reference"], strict=True):
            for (p, q), k in ((exchange, 3), (reference, -3)):
                expected._put(p, q, expected.read(p, q) + k)
            if case.schedule == "interleaved":
                expected.step()
        assert not any(expected.divergence().values())
        e, b = study.field_word(chart, expected)
        assert e + b == case.displacement
        if case.schedule == "interleaved":
            for _ in words[case.name]:
                expected.step(inverse=True)
            assert any(case.displacement[len(chart.edges):])
        else:
            cycle = set(zip(study.RING, study.RING[1:] + study.RING[:1], strict=True))
            sign = {"tree": 0, "ring_cw": 1, "ring_ccw": -1}[case.name]
            assert e == tuple(3 * sign * (int((p, q) in cycle) - int((q, p) in cycle)) for p, q in chart.edges)
            assert not any(b)
        input_e, input_b = study.field_word(chart, expected)
        assert input_e + input_b == case.input_displacement


def test_rejects_archive_source_mismatch_occupied_receiver_and_unenrolled_command():
    chart = study.aperture()
    stocks, field = study.prepare(chart)
    bad = chart.gateways.copy()
    edge = study.SOURCES[0]
    rank, left, right, _ = bad[edge]
    bad[edge] = (rank, left, right, -3)
    with pytest.raises(ValueError, match="archive does not support"):
        study.prepare(replace(chart, gateways=bad))
    a, hub, b = study.RING[:3]
    with pytest.raises(ValueError, match="vacant receiver"):
        study.replay(chart, stocks, field, ((a, hub), (b, hub)), ticks=0)
    with pytest.raises(ValueError, match="unenrolled"):
        study.replay(chart, stocks, field, ((a, b),), ticks=0)


def test_native_port_counts_include_all_complementary_heralds_and_match_the_controls():
    bank = study.result()["path_meter"]
    panels = bank["panels"]
    shots = bank["shots_per_basis_and_panel"]
    eps = Fraction(bank["hoeffding_absolute_half_width"])
    assert bank["simultaneous_proportions"] == len(panels) * 2 == 56
    for row in panels:
        for field, probability in zip(("x_plus_minus", "y_plus_minus"), row["plus_probabilities_xy"], strict=True):
            plus, minus = row[field]
            assert plus + minus == shots
            assert abs(Fraction(plus, shots) - Fraction(probability)) <= eps
    native = {(row["moving_ports"], row["route"], row["clock"]): row for row in panels if row["control"] == "native"}
    assert len(native) == 24
    charged_tree = native[((5, 5), "tree", "stopped")]
    assert charged_tree["x_plus_minus"] == (shots, 0)
    assert native[((5, 5), "ring_cw", "stopped")]["plus_probabilities_xy"] == ["1/2", "1/2"]
    assert native[((4, 5), "tree", "stopped")]["plus_probabilities_xy"] == ["1/2", "1/2"]
    controls = {row["control"]: row for row in panels if row["control"] != "native"}
    assert controls["added_path_minus"]["x_plus_minus"] == (0, shots)
    assert controls["added_path_i"]["y_plus_minus"] == (shots, 0)
    assert controls["retained_origin_marker"]["plus_probabilities_xy"] == ["1/2", "1/2"]
    assert controls["empty_material"]["plus_probabilities_xy"] == ["1", "1/2"]
    assert [row["probability"] for row in bank["unconditional_native_x_plus"]] == ["3/4"] + ["5/8"] * 5


def test_native_gate_phases_reach_both_quadratures_and_common_phase_cancels(monkeypatch):
    chart = study.aperture()
    upper = (4, 4)
    lower = (5, 5)
    stocks, field = study.prepare(chart, upper)
    charged = study.prepare(chart, lower)
    # A closed circulation threads exactly one rim edge. The neutral singles
    # move across this input without changing it or recording either path.
    p, q = study.RING[4:]
    face, = (f for f in chart.faces if set(f) & set(study.RING) == {p, q})
    perimeter = tuple(zip(face, face[1:] + face[:1]))
    sense = 1 if (p, q) in perimeter else -1
    for a, b in perimeter:
        field._put(a, b, field.read(a, b) + sense)

    original = study.swap_term
    common = (3 + 4 * sp.I) / 5

    def phased_swap(left, right, flux):
        term = original(left, right, flux)
        link_phase = sp.I ** ((flux > 0) - (flux < 0))
        return replace(term, amplitude=common * link_phase)

    monkeypatch.setattr(study, "swap_term", phased_swap)
    reference = study.replay(chart, stocks, field, study.route_words()["reference"], ticks=0)
    assert sp.im(reference.amplitude).expand() != 0
    neutral = study._measure(chart, stocks, field, "stopped")
    charged_cases = study._measure(chart, *charged, "stopped")
    empty = study._measure(chart, dict.fromkeys(chart.sites, 0), ElectricField(chart.edges, faces=chart.faces),
                           "stopped", blank=True)
    bank = study.path_meter({upper: neutral, lower: charged_cases}, {upper: Fraction(1, 2), lower: Fraction(1, 2)},
                            empty[0])
    by_route = {row["route"]: row["plus_probabilities_xy"] for row in bank["panels"]
                if row["control"] == "native" and row["moving_ports"] == upper}
    assert by_route == {"tree": ["1", "1/2"], "ring_cw": ["1/2", "1"], "ring_ccw": ["1/2", "0"]}
    assert [case.sharp_overlap for case in neutral] == [1, 1, 1]
