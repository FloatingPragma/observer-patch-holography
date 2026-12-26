"""A matched control. Only alternate disagreements reverse a target sign."""

from .. import law


def settle(level, seed, *, order=0, launch=None, pulse=None, positions=(1,)):
    waiting = set()

    def compare(h, j, different):
        if not different:
            return False
        # The two endpoints store one local copy each. An update at one
        # end never changes what the other can read before its own update.
        if (h, j) in waiting:
            waiting.remove((h, j))
            return False
        waiting.add((h, j))
        return True

    return law.settle_with(level, seed, order, launch, False, pulse, compare, positions)
