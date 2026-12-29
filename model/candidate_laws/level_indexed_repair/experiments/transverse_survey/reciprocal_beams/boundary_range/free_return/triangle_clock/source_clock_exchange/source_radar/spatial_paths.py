"""Allocate distinct paid transfers to six distance bounds on one stationary reconstruction."""

from argparse import ArgumentParser
from collections import Counter, defaultdict, deque
from itertools import pairwise
from math import log, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FREE = HERE.parents[2]
lab = run_path(str(FREE / "read.py"))

# After inspecting the grant, freeze these paths. A name recurs at the same
# spatial position only under the stationary interpretation being tested.
CHAINS = (
    (47, 26, 13),
    (47, 26, 13),
    (47, 30, 15, 4, 13),
    (47, 70, 97, 68, 45, 66, 43, 24, 13),
    (51, 30, 15, 28, 17, 6, 1, 4, 13),
    (51, 72, 49, 74, 55, 32, 17, 6, 1, 2, 11, 24, 13),
)


def key(x, y):
    return tuple(sorted((x, y)))


def certificate():
    reader = lab["Reader"](lab["site_books"](1503, 11))
    flights = lab["load"](FREE / "held-books.json.gz")["1503/11"]["flights"]
    for words in flights[:36]:
        path, legs = reader.read(words, 47)
    left, right = [
        i
        for i, (_, _, received) in enumerate(legs, 1)
        if received and received[0] == 0 and received[2] in (1933, 1934)
    ]
    assert right - left == 674 and path[left] == path[right] == 0
    assert legs[left - 1][0] == (7, 0, 644) and legs[right - 1][0] == (5, 2, 638)

    available = defaultdict(deque)
    degree = Counter()
    for i in range(left, right):
        ticket, issue, receipt = legs[i]
        u, v = path[i : i + 2]
        assert u == ticket[0] == issue[0] and v == receipt[0]
        available[key(u, v)].append((i - left + 1, ticket, u, v))
        degree.update([u, v])

    allocated = []
    for chain in CHAINS:
        used = []
        for u, v in pairwise(chain):
            # A spatial segment may be used in reverse. Each real ticket
            # and its leg number are spent at most once across all chains.
            number, ticket, payer, recipient = available[key(u, v)].popleft()
            assert {u, v} == {payer, recipient}
            used.append((number, ticket, (payer, recipient) != (u, v)))
        allocated.append(used)
    assert [p[0] for p in CHAINS] == [47] * 4 + [51] * 2
    assert {p[-1] for p in CHAINS} == {13}
    all_legs = [row for chain in allocated for row in chain]
    assert (
        len({row[0] for row in all_legs})
        == len({row[1] for row in all_legs})
        == len(all_legs)
    )
    assert degree[47] == 4 and degree[51] == 2 and degree[13] == 6
    return allocated


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--tickets", action="store_true", help="print every allocated bilateral ticket"
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = certificate()
    if args.tickets:
        for path, chain in zip(CHAINS, result):
            print(path, chain)
    print(
        sum(map(len, result)),
        "distinct transfers on six chains. Conditional floor:",
        f"{sqrt(1024 * log(3)):.8f}",
        "Planck times.",
    )
