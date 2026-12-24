"""Sufficient detector precision uniformly over positive gains of at least one."""

from flint import fmpq as Q
from ..hinge.screen import Screen
from .blind import catalogue, compatible


def first_clear(experiment):
    # Always allow the other model an arbitrary positive gain.
    result = {}
    for key, (reading, error) in experiment.items():

        def possible(bits):
            return (
                other
                for other, (words, uncertainty) in experiment.items()
                if other != key
                and compatible(reading, error + Q(1, 1 << bits), words, uncertainty)
            )

        def bound(require_event):
            low, high = -1, 65
            while high - low > 1:
                b = (low + high) // 2
                if any(not require_event or k[0] != key[0] for k in possible(b)):
                    low = b
                else:
                    high = b
            return high if high < 65 else None

        result[key] = (bound(True), bound(False))
    return result


if __name__ == "__main__":
    from collections import Counter

    table = catalogue(Screen(3), 63)
    bounds = first_clear(table)
    for name in ("ratio", "fixed", "quiet"):
        print(name)
        for i in range(2):
            print(Counter(u[i] for k, u in bounds.items() if k[1] == name))
        print([(k, u) for k, u in bounds.items() if k[1] == name and k[2] in (73, 134)])
