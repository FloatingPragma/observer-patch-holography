"""Bound every ordered relocation, then demand actual paid witnesses for the rest."""

from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from books import Q, contacts, launches, one_contact  # noqa: E402
from all_lengths import compare, neighbourhood  # noqa: E402
from guides import next_after  # noqa: E402


def classify(sign, possible):
    """Filter the necessary count tables by the final payment order."""
    moves = set()
    for s, t in possible:
        a, b = Q.get(s, 0), Q.get(t, 0)
        if not a:
            assert b == sign and t in contacts(s)
        elif not b:
            assert a + sign == 3 and t in contacts(s)
        else:
            assert a + sign == 3 and b == sign
            # Immediately before the first receipt at T the entire sign
            # must be at its payer. Only this intermediary can qualify.
            j, = set(contacts(s)) & set(contacts(t))
            assert j not in Q and (s, j) in possible
            assert [v for v in contacts(t) if (s, v) in possible] == [j]
            # With no complete source turn, no directed edge can repeat.
            # T has no earlier issue, so J can pay at most twice.
            if next_after(j, s, contacts) != t:
                continue
        moves.add((sign, s, t))
    return moves


def main():
    targets, region, bound = neighbourhood(Q)
    assert (len(targets), len(region), bound) == (85, 148, 24)
    witnessed = launches() | one_contact()
    accepted = set()
    total = 0
    for sign in (1, 2):
        excluded, possible, turns = compare(Q, sign, targets, region, bound, targets)
        assert not turns, turns
        assert sum(excluded.values()) + len(possible) == 85 * 84
        total += len(possible)
        moves = classify(sign, possible)
        assert moves == {e for e in witnessed if e[0] == sign}
        print(sign, len(possible), "local candidates,", len(moves), "witnessed")
        accepted.update(moves)

    assert total == 237 and len(accepted) == 204
    kinds = Counter((Q.get(u, 0) * m % 3, Q.get(v, 0) * m % 3) for m, u, v in accepted)
    assert kinds == {(2, 0): 66, (2, 1): 33, (0, 1): 105}
    print("Both signs, 14280 ordered pairs, 14076 excluded, 204 realized.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
