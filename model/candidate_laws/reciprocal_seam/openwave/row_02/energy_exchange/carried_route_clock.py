"""Compare an auxiliary neutral clock held by the tag on matched sharp timing replicas."""

from cmath import phase
from functools import cache
from itertools import pairwise
from math import cos, isclose, pi, sin

from model.experiments.joined_seam.replay import VACANT, WEAK_DOWN, charged_write
from model.experiments.joined_seam.running_clock import material_rate

from ....electric import CHARGE_THIRDS, ElectricField, flux_after, repair_terms, swap_term
from ...row_09.field_source_threshold import closed_loop
from .staged_echo import CALENDAR, OPEN_CONTROL, PARTNER, RECEIVER, RIM, SOURCE, form


def _timing_events(hops, field_steps):
    """Restore the intervening face appointments of either of the two staged itineraries."""
    if not isinstance(field_steps, int) or field_steps < 4:
        raise ValueError("The staged experiment requires four face appointments, plus any initial dwell.")
    hops = [tuple(hop) for hop in hops]
    for calendar in (CALENDAR, OPEN_CONTROL):
        events = [None] * (field_steps - len(calendar))
        ordered = []
        position = 0
        for movement in calendar:
            for _ in range(abs(movement)):
                target = (position + (1 if movement > 0 else -1)) % len(RIM)
                handoff = (RIM[position], RIM[target])
                ordered.append(handoff)
                events.append(handoff)
                position = target
            events.append(None)
        if position == 0 and ordered == hops:
            return events
    raise ValueError("The supplied exchanges do not reproduce a registered staged rim itinerary.")


def _quadratures(hand):
    """Return Z and X expectations for a local two-component, real Pauli-Y hand."""
    a, b = hand
    return complex(a * a - b * b, 2 * a * b)


def _rotation(a, b, angle):
    return a * cos(angle) - b * sin(angle), a * sin(angle) + b * cos(angle)


@cache
def _calibration():
    # Shared stationary reference exposures 0 and pi/6 fix the conversion. An
    # independently prepared third reference at 2*pi/6 checks the conversion.
    angle = pi / 6 * float(material_rate())
    blank = _quadratures((1.0, 0.0))
    first = _quadratures(_rotation(1.0, 0.0, angle))
    third = _quadratures(_rotation(1.0, 0.0, 2 * angle))
    scale = phase(first / blank)
    if not 0 < scale < pi or not isclose(phase(third / first), scale, abs_tol=1e-12):
        raise ValueError("The reference hand failed its shared-event calibration.")
    return angle, scale


def _read_arm(events, *, moving, gate_transfers):
    angle, scale = _calibration()
    edges, reference, stocks = form(0)
    home, peer = (VACANT, WEAK_DOWN) if moving else (WEAK_DOWN, VACANT)
    amplitude, = (weight for word, weight in charged_write(WEAK_DOWN, VACANT).items()
                  if word[2:] == (home, peer))
    branch_weight = float(abs(amplitude) ** 2)
    assert branch_weight == 0.5
    stage_flux = flux_after(WEAK_DOWN, VACANT, home, peer)
    field = ElectricField(edges, {**reference, (SOURCE, RECEIVER): stage_flux}, faces=[RIM])
    stocks.update({SOURCE: home, RECEIVER: peer})
    owner = RECEIVER if moving else SOURCE
    initial_owner = owner
    hands = {SOURCE: (1.0, 0.0)}
    trace = [_quadratures(hands[SOURCE])]
    if moving:
        hands[RECEIVER] = hands.pop(SOURCE)
    assert _quadratures(hands[owner]) == trace[0]
    current = RECEIVER
    transported = 0
    for handoff in events:
        if handoff is None:
            position = RIM.index(current)
            for a, b in ((SOURCE, PARTNER), (current, RIM[(position + 1) % len(RIM)])):
                term, = repair_terms(stocks[a], stocks[b], field.read(a, b))
                assert (term.left, term.right, term.flux, term.amplitude) == (
                    stocks[a], stocks[b], term.prior_flux, 1)
                field.apply_term(a, b, term)
            field.step()
        else:
            a, b = handoff
            assert a == current
            term = swap_term(stocks[a], stocks[b], field.read(a, b))
            assert term.amplitude == 1 and term.flux - term.prior_flux == (3 if moving else 0)
            field.apply_term(a, b, term)
            stocks[a], stocks[b] = term.left, term.right
            if moving:
                assert a == owner and b not in hands
                hands[b] = hands.pop(a)
                owner = b
                transported += 1
            current = b
        assert stocks[owner] == WEAK_DOWN and field.enclosed([owner]) == CHARGE_THIRDS[WEAK_DOWN]
        if handoff is None or not gate_transfers:
            hands[owner] = _rotation(*hands[owner], angle)
        # Each prefix quadrature is read on fresh sharp timing copies. The
        # corresponding intermediate read is never made in the coherent echo.
        trace.append(_quadratures(hands[owner]))
    assert owner == initial_owner and current == RECEIVER
    assert all(field.enclosed([site]) == CHARGE_THIRDS[value] for site, value in stocks.items())
    assert stage_flux + flux_after(home, peer, WEAK_DOWN, VACANT) == 0
    # The marked arm can be analyzed in the original blank channel. On that
    # outcome its adjoint brings the neutral hand to the common source.
    if moving:
        hands[SOURCE] = hands.pop(RECEIVER)
    assert _quadratures(hands[SOURCE]) == trace[-1]
    differences = [phase(after / before) for before, after in pairwise(trace)]
    assert all(-1e-12 <= delta < pi for delta in differences)
    ticks = sum(differences) / scale
    assert isclose(ticks, round(ticks), abs_tol=1e-10)
    # Independent terminal prediction from the commuting neutral factor.
    active = sum(event is None or not gate_transfers for event in events)
    assert abs(trace[-1] - complex(cos(scale * active), sin(scale * active))) < 1e-12
    return {
        "stage_owner": initial_owner, "pre_adjoint_owner": owner,
        "tagged_rim_transfers": transported, "elapsed_hand_pulses": round(ticks),
        "unwrapped_radians": round(sum(differences), 12),
        "endpoint_principal_radians": round(phase(trace[-1]), 12),
        "endpoint_positive_probabilities_Z_X": [round((1 + s) / 2, 12)
                                                for s in (trace[-1].real, trace[-1].imag)],
        "sharp_stage_probability": branch_weight,
        # The staged write's adjoint has the conjugate coefficient for the
        # original blank. This probability is conditional on the resolved arm.
        "conditional_blank_reunion_probability": branch_weight,
    }


def carried_comparison(hops, field_steps):
    """Run two matched timing arms and a transfer-gated sensitivity control.

    Each booked exchange and face appointment supplies one pi/6 exposure to the
    commissioned neutral hand. Staging and its adjoint supply zero exposure.
    The running hand follows the sharp charge under the dressed full exchange
    and is read on separate timing replicas. Its clock drive is apparatus.
    """
    events = _timing_events(hops, field_steps)
    moving = _read_arm(events, moving=True, gate_transfers=False)
    parked = _read_arm(events, moving=False, gate_transfers=False)
    gated = _read_arm(events, moving=True, gate_transfers=True)
    return {
        "radians_per_armed_pulse": round(_calibration()[1], 12),
        "one_pulse_exposure": "pi/6 in joined-hand exchange units",
        "field_appointments": field_steps, "formation_coin": 0, "blank_reunion_owner": SOURCE,
        "moving": moving, "parked": parked, "transfer_gated_moving": gated,
        "moving_minus_parked_pulses": moving["elapsed_hand_pulses"] - parked["elapsed_hand_pulses"],
        "gated_minus_parked_pulses": gated["elapsed_hand_pulses"] - parked["elapsed_hand_pulses"],
        "scope": "Computed local hand quadratures on fresh sharp timing replicas. "
                 "The neutral hand and pulse menu are commissioned apparatus. The gated control "
                 "detects time spent with its drive off. A free charged phase remains unmeasured.",
    }
