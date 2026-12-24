"""Audit what an observer would infer if several shortest paths first change a report."""

from flint import arb
from . import relay, tracer, tracer_inverse as inverse


def assess(words):
    """This observer does not know the distance, sign or multiplicity."""
    for position, packet in enumerate(words, 1):
        widths = [tracer.spread(x) for x in packet.T]
        changed = [k for k, w in enumerate(widths) if w > 2 * relay.EPS]
        if changed:
            break
    else:
        return None
    options, tail = inverse.distances(max(widths), abs(words[0, 0, 0]), relay.BITS)
    if tail is not None:
        raise ValueError("A detected contrast should bound the distance")
    outcome = dict(position=position, lanes=len(changed), options=options)
    if len(changed) != 1:
        return dict(**outcome, stop="lanes")
    [k] = changed
    column = packet[:, k]
    slots = [i for i in range(3) if column[i - 1] == column[i - 2]]
    if len(slots) != 1:
        return dict(**outcome, stop="shape")
    if len(options) != 1:
        return dict(**outcome, stop="range")
    [slot] = slots
    [value] = options
    times = tracer.clock(*words[:2], packet)
    if times != [abs(value)]:
        return dict(**outcome, stop="clock")
    predictions, _ = inverse.predict(words[0], abs(value), k, column[slot - 1])
    hidden = arb(column[slot], relay.EPS)
    for (_, sign), forecast in predictions.items():
        if sign * abs(value) == value and forecast.overlaps(hidden):
            return dict(**outcome, stop="accepted")
    return dict(**outcome, stop="response")


def panel(books, paths, depth):
    rows = []
    for j, visible in books.items():
        if paths[j]:
            continue
        d = depth[j]
        result = assess(visible)
        if result is None:
            rows.append([j, d, None, 0, [], "silent"])
            continue
        rows.append(
            [
                j,
                d,
                result["position"],
                result["lanes"],
                result["options"],
                result["stop"],
            ]
        )
    return rows
