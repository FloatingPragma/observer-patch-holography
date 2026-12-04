"""Verify the physical transpositions and independently predict the primitive field taps."""

from fractions import Fraction as F
from itertools import product

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.layer2_predictions.same_flight import compatibility as hardware
from model.candidate_laws.reciprocal_seam.openwave.row_28.layer2_predictions.same_flight import timing


def test_full_physical_permutation_leaves_the_clock_basis_and_spectators_intact():
    reserved = {a: timing.chip(a)[0] for a in (timing.SOURCE,timing.RECEIVER,timing.SECOND_RECEIVER)}
    frame = hardware.physical_layout(reserved)
    _, trees, anchors, edges = frame
    legal = {frozenset(edge) for edge in edges}
    for face, direction in product((0,1,2), (-1,1)):
        for a,b,word in hardware.plan_swaps(face, direction, frame):
            # Distinct symbolic stock at every primitive port. Equal sharp
            # labels in a real preparation could hide an unwanted permutation.
            ports = {(owner, index) for owner in trees for index in range(12)}
            permutation = {p:p for p in ports}
            for p,q in word:
                assert frozenset((p,q)) in legal
                assert p[1] not in reserved.get(p[0],()) and q[1] not in reserved.get(q[0],())
                permutation[p],permutation[q] = permutation[q],permutation[p]
            assert {p:q for p,q in permutation.items() if p != q} == {
                anchors[a]:anchors[b], anchors[b]:anchors[a]}
    invalid = {**reserved, timing.SOURCE: (2,)}
    with pytest.raises(ValueError,match="gateway is disconnected"):
        hardware.physical_layout(invalid)


def test_three_primitive_field_faces_read_their_own_free_law():
    result = hardware.result()
    assert result["independent_clock_tip_basis_words"] == 12
    assert result["native_owner_edges"] == 16 and result["owners"] == 14
    assert result["owner_face_gram"] == [[6,-1,0],[-1,6,-1],[0,-1,6]]
    g = np.array([[22,-5,0],[-5,22,-5],[0,-5,22]], dtype=object)
    assert result["lifted_face_gram"] == g.tolist()
    for i, arm in enumerate(result["booked_circuits"]):
        face = i//2
        assert arm["changed_primitive_seams"] == len(result["primitive_faces_owner_and_port"][face]) == 22
        assert arm["owner_tour"][0] == arm["owner_tour"][-1]
        initial = 3*arm["signed_turn"]*g[:,face]
        assert list(map(F, arm["initial_primitive_curls"])) == initial.tolist()
        previous = np.zeros(3, dtype=object)
        current = -F(1,3)*initial
        for pair in arm["primitive_private_tap_increments"]:
            assert list(map(F,pair)) == [current[0]/3,current[2]/3]
            previous,current = current,2*current-previous-g@current/9
        assert arm["primitive_private_odd_cosines"] == ([None,None] if face == 1 else ["-2/9","-2/9"])
