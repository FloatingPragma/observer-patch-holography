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
