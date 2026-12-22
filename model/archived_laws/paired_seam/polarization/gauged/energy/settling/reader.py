"""Infer a local frequency, ratios of ticks and spin transport from phase records."""

from .....conversion import times
from ...timing.reader import overlap, ratio
from .experiment import AXES, Setting


def read(data, homes, loop_weights):
    """The input has no counter labels, generator, transport matrix or exposure values."""
    x, a, c = homes

    def bare(home, i):
        return (data[Setting(home, i, "base")]+data[Setting(home, i, "reverse")]).scale(.5)

    def field(home, i):
        return data[Setting(home, i, "base")]-data[Setting(home, i, "loop")]

    def response(home, i, other, j):
        return data[Setting(home, i, "base")]-data[Setting(home, i, "source", other, j)]

    def clock_pair(left, i, right, j):
        return ratio(response(right, j, left, i), response(left, i, right, j))

    def same_mode():
        same = {i: ratio(bare(c, i), bare(x, i)) for i in AXES}
        return {"far_over_zero_same_mode": same, "common_rate": overlap(*same.values())}

    if any(field(x, i).low <= 0 for i in AXES):
        return dict(same_mode(), exchange_in_steps=None)

    # Only observer 0's contrasts enter the energy and price calibration.
    m = {j: overlap(*(ratio(response(x, i, a, j), field(x, i)).scale(1.5*loop_weights[x])
                      for i in AXES if i != j)) for j in AXES}
    bias = overlap(*(ratio(field(x, i), bare(x, i)).scale(1/loop_weights[x]) for i in AXES))
    start_tick = overlap(*(ratio(bare(x, i), m[i].scale(2)) for i in AXES))

    # Only charged heads supply the two clock comparisons. Reserve the neutral hand.
    middle = clock_pair(x, 0, a, 6)
    far = times(middle, clock_pair(a, 0, c, 6))
    predicted = times(bare(x, 8), far)
    observed = bare(c, 8)
    overlap(predicted, observed)
    out = same_mode()
    overlap(far, out["common_rate"])
    reverse_roles = times(clock_pair(x, 6, a, 0), clock_pair(a, 6, c, 0))
    overlap(far, reverse_roles)
    out.update(exchange_in_steps=m, coupling_times_step=bias, middle_over_zero=middle,
               far_over_zero=far, swapped_roles=reverse_roles, neutral_prediction=predicted,
               neutral_reading=observed)
    rates = {x: start_tick, a: times(middle, start_tick), c: times(far, start_tick)}
    out["ticks_in_step_units"] = rates

    # Predict a distinct-component change on each contact, then resolve the
    # exchange term when source and sensor use the same component.
    contacts = []
    for left, right in ((x, a), (a, x), (a, c), (c, a)):
        factor = times(bias, rates[left]).scale(4/3)
        for i in AXES:
            for j in AXES:
                if i != j:
                    overlap(response(left, i, right, j), times(factor, times(m[i], m[j])))
            overlap(field(left, i), times(times(rates[left], bias), m[i]).scale(2*loop_weights[left]))
        spin = []
        for j in (0, 1):
            values = [ratio(response(left, i, right, i+j), factor)-times(m[i], m[i])
                      for i in AXES]
            recovered = overlap(*values)
            if recovered.high < 0:
                raise ValueError("Negative squared transport")
            spin.append(recovered)
        contacts.append({"edge": (left, right), "spin_power_in_steps": spin})
    out["contacts"] = contacts
    return out
