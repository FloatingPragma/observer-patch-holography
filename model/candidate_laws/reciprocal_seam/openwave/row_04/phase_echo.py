"""Return a freely evolved electric record to the joint detector at pair formation."""

import argparse
from fractions import Fraction
import json

from model.experiments.joined_seam.replay import WEAK_DOWN, WEAK_UP

from ...electric import swap_term
from .released_phase import density_on, field_word, load_chart, opposite_x, prepare, require


def circulation(field, face):
    return sum(field.read(a, b) for a, b in zip(face, face[1:] + face[:1], strict=True))


def read_echo(chart, booked, ticks, forward_twist=False, inverse_twist=False,
              phase_flip=False, copy_bit=False):
    """Commission the indicated coherent curl lift and a separate return instrument.

    The sign lift multiplies a sharp incoming word by -1 when the first face
    has positive circulation. Its adjoint applies the same sign to the
    reconstructed preimage. This diagonal operation preserves every sharp read.
    """
    a, b = chart.source
    reference = prepare(chart, False)
    limbs = prepare(chart, booked)
    for limb, original in zip(limbs, reference, strict=True):
        require((limb.collar, limb.left_at_birth) == (original.collar, original.left_at_birth),
                "Different birth columns")
        if phase_flip and limb.left_at_birth == WEAK_DOWN:
            limb.amplitude *= -1
        if copy_bit:
            # An orthogonal distinguishing bit accompanies the unread collar.
            limb.collar = (*limb.collar, limb.left_at_birth)
        for _ in range(ticks):
            if forward_twist and circulation(limb.field, chart.faces[0]) > 0:
                limb.amplitude *= -1
            limb.field.step()
        for _ in range(ticks):
            limb.field.step(inverse=True)
            if inverse_twist and circulation(limb.field, chart.faces[0]) > 0:
                limb.amplitude *= -1
        if booked:
            r = chart.receiver
            inverse = swap_term(limb.stocks[r], limb.stocks[b], limb.field.read(r, b))
            limb.field.apply_term(r, b, inverse)
            limb.stocks[r], limb.stocks[b] = inverse.left, inverse.right
        require(limb.stocks == original.stocks and field_word(chart, limb.field) == field_word(chart, original.field),
                "The reverse bookings failed to recover the complete sharp birth word")
    # This meter compares only the two founding stocks and the linking flux.
    return density_on(chart, limbs, (a, b), {chart.edges.index((a, b))}, set())


def face_gram(chart):
    rims = []
    for face in chart.faces:
        signs = {}
        for a, b in zip(face, face[1:] + face[:1], strict=True):
            signs[tuple(sorted((a, b)))] = 1 if a < b else -1
        rims.append(signs)
    return tuple(tuple(sum(sign * right.get(edge, 0) for edge, sign in left.items())
                       for right in rims) for left in rims)


def relative_record(chart, limbs):
    """Oriented electric circulation and magnetic differences of the two branches."""
    upper, lower = (next(s.field for s in limbs if s.left_at_birth == tag) for tag in (WEAK_UP, WEAK_DOWN))
    curls = tuple(circulation(upper, f) - circulation(lower, f) for f in chart.faces)
    _, first = field_word(chart, upper)
    _, second = field_word(chart, lower)
    return curls, tuple(x - y for x, y in zip(first, second, strict=True))


def kick(record, gram, mask, inverse):
    """Apply one forward or reverse curl update with the indicated faces open."""
    curls, magnetic = record
    opened = tuple(j for j in range(len(gram)) if mask & (1 << j))
    direction = -1 if inverse else 1
    h = Fraction(direction, 3)
    if not inverse:
        magnetic = tuple(b - h * y if i in opened else b
                         for i, (b, y) in enumerate(zip(magnetic, curls, strict=True)))
    curls = tuple(y + h * sum(row[j] * magnetic[j] for j in opened)
                  for y, row in zip(curls, gram, strict=True))
    if inverse:
        magnetic = tuple(b - h * y if i in opened else b
                         for i, (b, y) in enumerate(zip(magnetic, curls, strict=True)))
    return curls, magnetic


def reachable(start, count, gram, inverse):
    """Minimum number of open-face updates to each sharp difference word."""
    costs = {start: 0}
    for _ in range(count):
        after = {}
        for word, cost in costs.items():
            for mask in range(1 << len(gram)):
                next_word = kick(word, gram, mask, inverse)
                total = cost + mask.bit_count()
                if next_word not in after or total < after[next_word]:
                    after[next_word] = total
        costs = after
    return costs


def minimum_return(opening, released, ticks, gram):
    """Exhaust an equal-duration inverse calendar with eight face subsets per tick."""
    # Reversibility lets us meet halfway. Keep the cheapest route to each word.
    middle = ticks // 2
    early = reachable(released, middle, gram, inverse=True)
    late = reachable(opening, ticks - middle, gram, inverse=False)
    return min(early[word] + late[word] for word in early.keys() & late.keys())


def compare(chart, booked):
    limbs = prepare(chart, booked)
    gram = face_gram(chart)
    opening = relative_record(chart, limbs)
    word = opening
    all_faces = (1 << len(gram)) - 1
    horizons = []
    for n in range(1, 7):
        for limb in limbs:
            limb.field.step()
        word = kick(word, gram, all_faces, inverse=False)
        require(word == relative_record(chart, limbs), "Compressed curl differs from the native field")
        masks = []
        for mask in range(all_faces + 1):
            returned = word
            for _ in range(n):
                returned = kick(returned, gram, mask, inverse=True)
            if returned == opening:
                masks.append(mask)
        # All electric increments belong to the span of the face boundaries C.
        # Matching their three circulations implies matching every electric
        # difference because C^T C has full rank on this chart.
        cost = minimum_return(opening, word, n, gram)
        calendar = [2 ** min(j, len(gram)) - 1 for j in range(n, 0, -1)]
        returned = word
        for mask in calendar:
            returned = kick(returned, gram, mask, inverse=True)
        require(returned == opening and sum(mask.bit_count() for mask in calendar) == cost,
                "The local inverse calendar misses the measured minimum")
        horizons.append({"forward_ticks": n, "fixed_face_masks_restoring_field_difference": masks,
                         "minimum_open_face_updates": cost, "inverse_masks_in_order": calendar})
    phase_free = read_echo(chart, booked, 1)
    reversed_birth = read_echo(chart, booked, 1, phase_flip=True)
    dephased = (phase_free + reversed_birth) / 2
    copied = read_echo(chart, booked, 1, copy_bit=True)
    records = {"intact": phase_free, "phase_reversed": reversed_birth,
               "dephased": dephased, "copied_branch_bit": copied,
               "twisted_forward_plain_inverse": read_echo(chart, booked, 1, True, False),
               "twisted_forward_matched_adjoint": read_echo(chart, booked, 1, True, True)}
    for density in records.values():
        require(list(density.diagonal()) == [Fraction(1, 2), Fraction(1, 2)],
                "A sharp charge frequency changed across the phase controls")
    for n in (2, 3, 6, 18):
        require(read_echo(chart, booked, n, True, True) == phase_free, "Matched adjoint lost the birth phase")
    return {"inverse_calendars": horizons, "joint_birth_meter_opposite_x": {
        key: str(opposite_x(rho)) for key, rho in records.items()}}


def result():
    chart = load_chart()
    return {name: compare(chart, booked) for name, booked in (("parked", False), ("booked", True))}


def verify(data):
    for panel in data.values():
        expected = [([1, 3, 5, 7], 1), ([3, 7], 3), ([7], 6), ([7], 9), ([7], 12), ([7], 15)]
        for row, (masks, cost) in zip(panel["inverse_calendars"], expected, strict=True):
            require((row["fixed_face_masks_restoring_field_difference"], row["minimum_open_face_updates"]) == (masks, cost),
                    "Different minimum local echo or fixed-aperture return")
        require(panel["joint_birth_meter_opposite_x"] == {
            "intact": "1", "phase_reversed": "0", "dephased": "1/2", "copied_branch_bit": "1/2",
            "twisted_forward_plain_inverse": "0", "twisted_forward_matched_adjoint": "1"},
            "Unexpected phase-lift or dephasing control")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = result()
    if args.verify:
        verify(data)
        print("Verified both phase echoes, lift controls and minimum local inverse calendars.")
    else:
        print(json.dumps(data, indent=2))
