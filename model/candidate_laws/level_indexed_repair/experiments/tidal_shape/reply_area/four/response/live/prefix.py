"""Finite proof for the local gap rule with one uninterrupted buyer."""

from itertools import permutations, product

D = (1, 3, 8, 21, 55, 144, 377)


def next_issue(doors, start, feedback):
    # Advance by buyer payments along a passive prefix. A reverse payment
    # takes effect on the next front. Zero is back, one on, two outside.
    state = start
    for n in range(1, D[len(doors)] + 2):
        forward = 0  # Age of the buyer's new mark
        nxt = []
        for i, d in enumerate(doors):
            index, age, _ = state[i]
            back = int(n == feedback) if i+1 == len(doors) else state[i+1][2]
            age = age+1 if forward is None else forward
            amount = int(forward is not None) + back
            burst = (d+d)[index:index+amount]
            # Ignore a reply sent out of the prefix to the buyer.
            nxt.append(((index+amount) % 3, age, int(i > 0 and 0 in burst)))
            forward = age if 1 in burst else None
        state = tuple(nxt)
        if forward is not None:
            return state, n, forward
    raise AssertionError("Missing outward payment")


def check(depth, workers):
    count = 0
    for doors in product(permutations(range(3)), repeat=depth-1):
        fresh = ((0, 0, 0),)*len(doors)
        start, _, age = next_issue(doors, fresh, None)
        for wait in [None] + list(range(1, workers-depth+2)):
            end, n, later = next_issue(doors, start, wait)
            expected = D[depth-1] - (0 if wait is None else D[depth-2])
            assert n + age - later == expected and end == start
            # The next arrival cannot overtake the excursion being tested.
            assert n >= workers - depth + 1
        count += 1
    assert count == 6**(depth-1)


def run():
    for depth, workers in [(2, 3), (3, 6), (4, 14), (5, 6), (6, 6)]:
        check(depth, workers)
    for r, length in [(2, 4), (3, 7), (4, 15)]:
        # Back, forward, exit up to r-1. From r through length-1
        # pay on, then back. The terminal station first pays back.
        prefix = ((0, 1, 2),)*(r-1)
        state, _, age = next_issue(prefix, ((0, 0, 0),)*(r-1), None)
        wait = length - r + 1
        _, n, later = next_issue(prefix, state, wait)
        assert n >= wait
        assert n + age - later == D[r-1] - D[r-2] + 1
    print("All specified prefixes reset. The three longer paths miss by one.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
