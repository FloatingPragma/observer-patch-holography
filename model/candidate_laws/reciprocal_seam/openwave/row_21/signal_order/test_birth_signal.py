"""Checks using reciprocal native rows, analytic charge branches and a face-only recurrence."""

from copy import deepcopy
from fractions import Fraction as F

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_21.signal_order import birth_signal as study


def test_native_material_signal_retains_the_zero_flux_alternative():
    result = study.result()
    assert study.receipts.matches(study.OUT, result)
    assert [r[0] for r in result["incident_services"]] == [5, 20, 41, 43]
    birth = result["birth"]
    assert birth["archived_charge_thirds_after"] == [0, -3]
    assert birth["compatible_probability"] == "1/2"
    assert birth["compatible_collar_outcomes"] == [[0, 2], [1, 2]]
    assert birth["equal_prior_success_at_receiver"] == {"loads": "1", "outward_flux_thirds": "3/4"}
    # Independently enumerate the two terms in each weak singlet for either coin.
    readings = {(tuple(t["stocks"]), tuple(t["collar"])): (F(t["amplitude"]), tuple(t["outward_flux_thirds"]))
                for t in birth["preparations"]["double"]}
    assert readings == {((left, 9-left), (coin, 2)): ((F(1,2), (3,-3)) if left == 4 else (F(-1,2), (0,0)))
                        for coin in (0,1) for left in (4,5)}
    for arm in ("same_charge_single", "withheld_vacancy"):
        term, = birth["preparations"][arm]
        assert term["loads"][1] == 0 and term["collar"] is None and term["outward_flux_thirds"] == [0, 0]


def test_face_only_recurrence_predicts_every_held_seam_reading():
    field = study.result()["field"]
    control = field["rational_initial_field_control"]
    # Each face has an unshared edge. Together the four face circulations
    # span all cycles of this twenty-owner graph with two connected components.
    endpoints = set().union(*map(set, field["enrolled_faces"]))
    assert field["seam_count"] - len(endpoints) + 2 == control["cycle_dimension"] == 4
    assert control["independent_face_boundaries"] == len(field["enrolled_faces"]) == 4
    receiving_seam = tuple(control["receiving_seam"])
    flux = F(0)
    for face, coefficient in zip(field["enrolled_faces"], field["vacant_circulation_preparation"], strict=True):
        rim = study.cycle_edges(tuple(face))
        flux += F(coefficient) * (int(receiving_seam in rim) - int(receiving_seam[::-1] in rim))
    assert flux == F(control["required_outward_flux_thirds"]) == F(-1, 68)
    # Independently assemble the signed curl-curl stencil from neighbouring
    # polygons. In the archived orientation each shared side is traversed twice
    # with opposite sign. Each face has exactly six sides.
    faces = [{frozenset((a,b)) for a,b in study.cycle_edges(tuple(f))} for f in field["enrolled_faces"]]
    seed_edge = frozenset((study.DONOR, study.RECEIVER))
    first = [F(seed_edge in f) for f in faces]
    assert field["archived_face_curl_thirds"] == [-3*k for k in first]
    assert field["strict_services_on_active_faces"] == [[study.RECEIVER, study.DONOR, 43]]
    before = [F(0)]*len(first)
    current = first
    for target in field["magnetic_readings_after_updates"]:
        assert current == list(map(F, target))
        after = []
        for i, face in enumerate(faces):
            others = sum(len(face & other)*current[j] for j, other in enumerate(faces) if i != j)
            after.append(2*current[i] - before[i] - (len(face)*current[i]-others)/9)
        before, current = current, after
    assert field["first_nonzero_field_update"] == [3, 2, None, 1]


def test_changing_a_distant_primary_or_an_earlier_service_is_detected():
    rows = study.chart.load_chart()
    fake = deepcopy(rows)
    owner = fake[study.RECEIVER]
    raw = bytearray.fromhex(owner["native_hex"])
    raw[4] ^= 0x10
    owner["native_hex"] = raw.hex()
    with pytest.raises(ValueError, match="reciprocal read"):
        study.incident_schedule(fake)
    a, b = 1597150784, 1597150787
    for x, y, value in ((a,b,3), (b,a,-3)):
        rows[x]["electric"][rows[x]["neighbors"].index(y)] = value
    with pytest.raises(ValueError, match="complete active-face primary record"):
        study.differential_field(rows, 3)


def test_integer_circuit_closes_and_matches_the_archived_curl_on_every_face():
    rows = study.chart.load_chart()
    field = study.differential_field(rows, 3)
    control = field["booked_circuit_control"]
    route = control["charge_circuit_owners"]
    assert control["preparation_seams"] == 70
    assert route[0] == 1597150788
    assert len(set(route)) == len(route) == control["changed_seams_after_return"] == 10
    assert set(control["parked_reference_owners"]).isdisjoint(route)
    assert control["bilateral_service_ranks_in_booked_order"] == [8, 6, 37, 34, 35, 40, 41, 5, 4, 42]
    assert control["rank_43_flux_change_after_return"] == control["source_receiver_load_after_return"] == 0
    # Each forward hop of the negative weak stock leaves +3 thirds. Count
    # signed incidences independently of the swap and field implementations.
    oriented = set(zip(route, route[1:]+route[:1]))
    curls = [3*sum(((a,b) in oriented) - ((b,a) in oriented) for a,b in zip(face, face[1:]+face[:1]))
             for face in field["enrolled_faces"]]
    assert curls == control["face_curl_thirds_after_return"] == field["archived_face_curl_thirds"]
    assert control["magnetic_readings_after_updates"] == field["magnetic_readings_after_updates"]
    a, b = route[:2]
    rows[b]["ranks"][rows[b]["neighbors"].index(a)] = None
    with pytest.raises(ValueError, match="bilateral booking"):
        study.differential_field(rows, 3)
