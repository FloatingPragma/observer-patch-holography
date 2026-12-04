"""Reproduce the external Collider's pilot and return records on the local law."""

from copy import deepcopy
from fractions import Fraction

from tools.strict_json import load
from model.candidate_laws.reciprocal_seam.openwave.row_26.neutral_field_source.experiment import trial
from model.candidate_laws.reciprocal_seam.openwave.row_27.source_response.feedback import HERE, RECEIPT
from model.candidate_laws.reciprocal_seam.openwave.row_29.finite_pulse import STEP
from model.candidate_laws.reciprocal_seam.openwave.row_29.layer2_receiver.native_line import MANIFEST, choose_layout
from model.candidate_laws.reciprocal_seam.openwave.row_29.spatial_carrier import DONOR, HOME, prepare_wave, source


def test_native_feedback_receipt():
    receipt = load(RECEIPT)
    chart, keys, inner, _, digest = choose_layout(HERE.parents[2] / "runs")
    field, stocks, routes, _ = source(chart)
    home = (HOME, DONOR)
    sensor = inner[1]
    assert (receipt["manifest_sha256"], receipt["wiring_sha256"]) == (MANIFEST, digest)
    assert (receipt["pilot_seam"], receipt["return_seam"]) == (list(sensor), list(home))

    selected = {}
    for label, background in (
        ("ordinary", field),
        ("right_tour", prepare_wave(chart, field, stocks, routes, {keys[2]: 1})),
    ):
        saved = receipt["sources"][label]
        pilot = []
        for sign in (0, 1, -1):
            replica = (prepare_wave(chart, background, stocks, routes, {keys[0]: sign})
                       if sign else deepcopy(background))
            replica.step(STEP)
            pilot.append(replica.read(*sensor))
        energy = [Fraction(e)**2 / 2 for e in pilot]
        odd = (energy[1] - energy[2]) / 2
        even = (energy[1] + energy[2]) / 2 - energy[0]
        assert saved["pilot_E_blank_plus_minus"] == list(map(str, pilot))
        assert saved["pilot_U_blank_plus_minus"] == list(map(str, energy))
        assert (saved["odd"], saved["even"]) == (str(odd), str(even))
        assert saved["selected_faces"] == (2 if odd < 0 else 3)

        for park, trace_key in ((False, "forced_three_face_home_signed"),
                                (True, "forced_two_face_home_signed")):
            blank, tagged = [trial(chart, keys, [home], launch, park, background, stocks, routes)
                             for launch in (None, 0)]
            signed = [t[0] - b[0] for t, b in zip(tagged[:5], blank[:5], strict=True)]
            assert saved[trace_key] == list(map(str, signed))
            if park == (odd < 0):
                selected[label] = signed
                assert saved["selected_home_signed"] == list(map(str, signed))
    change = [moving - ordinary for moving, ordinary in
              zip(selected["right_tour"], selected["ordinary"], strict=True)]
    assert receipt["selected_home_right_minus_ordinary"] == list(map(str, change))
    assert change == [0, 0, 0, 0, Fraction(1, 2187)]
