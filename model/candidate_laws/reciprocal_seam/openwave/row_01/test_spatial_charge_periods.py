from fractions import Fraction

import pytest

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_01.spatial_charge_periods import ScreenDual, sampled_degree
from model.candidate_laws.reciprocal_seam.openwave.row_01.spatial_charge_source import HELD, source_camera, traverse
from model.candidate_laws.reciprocal_seam.openwave.row_01.spatial_degree import OUT, report


def square_screen(size=5, hole=False):
    def p(x, y):
        return y * size + x

    xy = {p(x, y): (x, y) for x in range(size) for y in range(size)
          if not hole or (x, y) != (size // 2, size // 2)}
    links = set()
    faces = []
    for a, (x, y) in xy.items():
        if x + 1 < size and p(x+1, y) in xy:
            links.add((a, p(x+1, y)))
        if y + 1 < size and p(x, y+1) in xy:
            links.add((a, p(x, y+1)))
        cell = (a, p(x, y+1), p(x+1, y+1), p(x+1, y))
        if x + 1 < size and y + 1 < size and set(cell) <= xy.keys():
            faces.append(cell)
    return ScreenDual(xy, links, faces, links), xy, dict.fromkeys(links, 0)


def test_spatial_crossings_primitive_orientation_and_covering():
    d, xy, field = square_screen()
    field[7, 12] = field[12, 17] = 3
    c = d.star(7)
    assert d.indices(c) == {7: 1}
    # Face centroids independently orient the contour in the physical chart.
    vertices = []
    for a, b in c:
        right, left = d.dual[min(a, b), max(a, b)]
        face = d.faces[right if a < b else left]
        vertices.append(tuple(sum(xy[p][i] for p in face) for i in range(2)))
    assert sum(x*v - y*u for (x, y), (u, v) in zip(vertices, vertices[1:] + vertices[:1])) > 0
    assert d.period(c, field) == 1
    back = tuple((b, a) for a, b in c[::-1])
    assert d.period(back, field) == -1
    assert d.indices(c + c) == {7: 2}
    assert d.period(c + c, field) == 2
    assert d.indices(c + back) == {}
    quiet, = d.contours([7, 12])
    assert d.period(quiet, field) == 1
    opposite, = d.contours([7, 12, 17])
    assert d.period(opposite, field) == 0
    with pytest.raises(ValueError, match="closed"):
        d.period(c[:-1], field)
    with pytest.raises(KeyError):
        d.period(c, {})


def test_exact_dual_gradient_and_circle_section():
    d, _, field = square_screen()
    field[7, 12] = field[12, 17] = 3
    potential = {face: Fraction((face + 1)**2, 11) for face in range(len(d.faces))}
    shifted = field.copy()
    for edge, (start, end) in d.dual.items():
        shifted[edge] += 3 * (potential[end] - potential[start])
    result = d.classify(shifted)
    assert result.generator == 1
    assert result.periods == d.classify(field).periods
    assert any(p for p in result.phases.values())
    for edge, (start, end) in d.dual.items():
        assert (result.phases[start] + shifted[edge] / 3 - result.phases[end]) % 1 == 0
    assert all(d.period(d.fundamental_cycle(c), shifted) == p for c, p in result.periods.items())


@pytest.mark.parametrize("thirds,period", [(Fraction(3, 2), Fraction(1, 2)), (1, Fraction(1, 3))])
def test_fractional_obstructions_and_aliases(thirds, period):
    d, _, field = square_screen()
    field[7, 12] = thirds
    c = d.star(7)
    result = d.classify(field)
    assert result.generator == period
    assert result.phases is None
    phases, _ = d.sample_phases(c, field, 6)
    with pytest.raises(ValueError, match="does not close"):
        sampled_degree(phases)
    field[7, 12] = 3
    phases, step = d.sample_phases(c, field, 1)
    assert step == 1 and sampled_degree(phases) == 0
    phases, step = d.sample_phases(c, field, 2)
    assert step == Fraction(1, 2)
    with pytest.raises(ValueError, match="Antipodal"):
        sampled_degree(phases)
    phases, step = d.sample_phases(c, field, 3)
    assert step == Fraction(1, 3) and sampled_degree(phases) == 1


def test_missing_interior_can_carry_an_independent_period():
    d, _, field = square_screen(7, hole=True)
    # A path from the rim of the missing cell to the outside of the camera.
    field[3, 10] = field[10, 17] = -3
    assert all(d.period(d.star(p), field) == 0 for p in d.neighbors if p not in d.boundary)
    result = d.classify(field)
    assert result.generator == 1
    chord = next(c for c, v in result.periods.items() if v)
    assert abs(d.indices(d.fundamental_cycle(chord))[17]) == 1


@pytest.mark.parametrize("removed_rings", [{3}, {1, 2, 3}])
def test_native_contour_encloses_disconnected_island(removed_rings):
    camera = source_camera()
    _, distances = traverse(camera.physical_neighbors, [HELD[0]])
    full = ScreenDual.from_camera(camera.gateways, camera.edges)
    region = full.measurable_region(p for p, distance in distances.items() if distance <= 6)
    contour, = full.contours(region)
    owners = {p for p, distance in distances.items() if distance not in removed_rings}
    cropped = ScreenDual.from_camera(camera.gateways, camera.edges, owners)
    expected = region & owners
    assert HELD[0] in expected
    assert cropped.indices(contour) == dict.fromkeys(expected, 1)
    reversed_walk = tuple((b, a) for a, b in reversed(contour))
    assert cropped.indices(reversed_walk) == dict.fromkeys(expected, -1)
    if 1 in removed_rings:
        with pytest.raises(ValueError, match="edge of the physical camera"):
            cropped.measurable_region([HELD[0]])


def test_missing_or_unresolved_instrument_inputs():
    d, _, field = square_screen()
    with pytest.raises(ValueError, match="edge of the physical camera"):
        d.measurable_region([0])
    with pytest.raises(ValueError, match="absent from the physical camera"):
        ScreenDual.from_camera([(1, 2)], [(1, 3)])
    with pytest.raises(ValueError, match="adjacent native triangles"):
        ScreenDual.from_camera([(0, 100)], [(0, 100)])
    with pytest.raises(ValueError, match="exact residues"):
        sampled_degree([0, 0.1, 0])
    field[7, 12] = 0.1
    with pytest.raises(ValueError, match="exact rational"):
        d.period(d.star(7), field)


def test_native_replay_and_scope():
    result = report()
    assert matches(OUT, result)
    p, held, cat = (result[k] for k in ("rank49", "rank5", "catalogue_rank1"))
    assert [p["camera_counts"]["independent_cycles"], cat["camera_counts"]["independent_cycles"]] == [590, 3]
    assert cat["other_birth_port_has_closed_enclosure"] is False
    assert p["synthetic_field_midpoint"]["enclosures_e"]["route"] == "-1"
    assert p["charged_origin_alias_at_tick_0"]["coarse_shortest_arc_degree"] == 0
    assert held["neutral_origin_alias_at_tick_1"]["coarse_shortest_arc_degree"] == -1
    assert p["charged_origin_alias_at_tick_0"]["sub_half_step_degree"] == -1
    assert held["neutral_origin_alias_at_tick_1"]["sub_half_step_degree"] == 0
    native = result["observable_native_colour"]
    for key in ("rank49", "rank5", "catalogue_rank1"):
        panel = result[key]
        for branch in panel["branches"]:
            moving = branch["charged_birth_port"] == panel["route"][0]
            stops = branch["records"]
            parked = stops["parked"]["enclosures_e"]
            transported = stops["transported"]["enclosures_e"]
            assert (parked["origin"], parked["destination"]) == (("-1", "0") if moving else ("0", "0"))
            assert (transported["origin"], transported["destination"]) == (("0", "-1") if moving else ("0", "0"))
    assert native["enclosures_e"] == {"colour": "1/3", "charged": "-1"}
    assert native["whole_camera"]["circle_section"] is False
    assert native["local_camera"]["circle_section"] is True
