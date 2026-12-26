"""A stationary delay selected from a contact's first comparison."""

from .. import law


def settle(seed, launch, sender=None, positions=(1,), receiver=None, wait=0, order=0):
    delayed = set()
    previous = {}

    def shift(h, j, different):
        edge = h, j
        if edge not in previous and different:
            delayed.add(edge)
        result = previous.get(edge, different) if edge in delayed else different
        previous[edge] = different
        return result

    opening = {}
    due = None

    def reply(h, r, heard):
        nonlocal due
        if h != receiver:
            return False
        reports = {j: law.field(word) for j, word in heard.items()}
        if r == 1:
            opening.update(reports)
        elif due is None and reports != opening:
            due = r + wait
        return r == due

    return law.settle_with(1, seed, order, launch, False, sender, shift, positions, reply)
