"""Folio Coincidence with marked priority. The final OPH law remains open."""

from heapq import heapify, heappop, heappush
from random import Random

from model.executable_model.carrier import Carrier, federation

M = 12
B = M * M
MARKS = (2, 10)
_RAMP = (-28, 0, -13, 0, 36, 0, 0, 0, 0, 0, 5, 0)
_OPENINGS = {
    20270711: _RAMP,
    20270712: tuple(_RAMP[-t] for t in range(M)),
    20270713: (-28, 0, 14, 0, 0, 0, 0, 0, 0, 0, 14, 0),
    20270714: (-24, 0, -6, 0, 24, 0, 0, 0, 0, 0, 6, 0),
}
SEEDS = tuple(_OPENINGS)


def _board(level):
    if type(level) is not int or level not in (0, 1, 2):
        raise ValueError("Choose federation level 0, 1 or 2")
    return federation(level)


def opening(seed, level=1):
    """Repeat one registered preparation at every home."""
    if type(seed) is not int or seed not in _OPENINGS:
        raise ValueError(f"Choose one of the registered seeds {SEEDS}")
    return list(_OPENINGS[seed]) * _board(level).cells


def contacts(board: Carrier):
    """Return the twelve paid destinations per holder in draw order."""
    neighbours = [set() for _ in range(board.cells)]
    for a, b in board.external:
        i, j = a // 12, b // 12
        neighbours[i].add(j)
        neighbours[j].add(i)
    peers = [[] for _ in range(M * board.cells)]
    for home, adjacent in enumerate(neighbours):
        if len(adjacent) != 3:
            raise ValueError("Folio needs three distinct neighbours at each home")
        for tab in range(M):
            group = [home * M + tab]
            group.extend(h * M + (tab - 1) % M for h in adjacent)
            for i in group:
                peers[i].extend(j for j in group if j != i)
    if any(len(row) != len(set(row)) or len(row) != 12 for row in peers):
        raise ValueError("Folio needs twelve distinct contacts per holder")
    return [sorted(row) for row in peers]


def deliver(board: Carrier, pages, observer):
    """Exchange pages with neighbouring homes until all reports arrive."""
    if not 0 <= observer < board.cells:
        raise ValueError("Unknown receiver")
    if [p["home"] for p in pages] != list(range(board.cells)):
        raise ValueError("Expected one page per home in address order")
    have = [{p["home"]: p} for p in pages]
    while any(len(inbox) < board.cells for inbox in have):
        following = [inbox.copy() for inbox in have]
        for a, b in board.external:
            i, j = a // 12, b // 12
            following[i].update(have[j])
            following[j].update(have[i])
        if all(len(old) == len(new) for old, new in zip(have, following)):
            raise ValueError("The federation is disconnected")
        have = following
    return [have[observer][h] for h in range(board.cells)]


def settle(board: Carrier, balances, *, seed, reverse=False):
    """Run every attempt to settlement, then compare both receivers' reports."""
    if len(balances) != M * board.cells or any(type(q) is not int for q in balances):
        raise ValueError("Supply an integer balance at every holder")
    if sum(balances):
        raise ValueError("Opening balances must sum to zero")
    peers = contacts(board)
    q = list(balances)
    paid = [0] * len(q)
    version = [0] * len(q)
    streams = [Random(f"Folio/{seed}/{i}") for i in range(len(q))]
    sent = [[] for _ in q]
    names = [[] for _ in q]

    def priority(i):
        marked = i % M in MARKS
        return marked, paid[i] if marked else 0, -i if reverse else i, i

    # Only a payment can change eligibility or priority. A refusal leaves
    # the same holder at the head of the queue for the next four draws.
    live = [priority(i) for i, amount in enumerate(q) if amount > 0]
    heapify(live)
    while live:
        i = live[0][-1]
        rng = streams[i]
        tickets = [rng.randrange(B + paid[i]) for _ in range(4)]
        mask = sum((ticket < B) << bit for bit, ticket in enumerate(tickets))
        left, right = [v % M if v < B else -1 for v in tickets[:2]]
        version[i] += 1
        event = [i, version[i], q[i], mask]
        j = -1
        if mask == 15:
            heappop(live)
            j = rng.choice(peers[i])
            version[j] += 1
            event.extend([j, version[j], q[j]])
            q[i] -= 1
            q[j] += 1
            paid[i] += 1
            if q[i] > 0:
                heappush(live, priority(i))
            if q[j] == 1:
                heappush(live, priority(j))
        sent[i].append(event)
        names[i].append([mask, left, right, int(left == right and left >= 0), j])

    if any(q):
        raise ArithmeticError("A balance remains at closure")

    # Group by sender and version for storage. Each incoming event carries
    # its recipient's own local version, which determines receipt order.
    pages = [
        dict(home=h, accounts=[], sent=[], received=[], names=[])
        for h in range(board.cells)
    ]
    for i, outgoing in enumerate(sent):
        page = pages[i // M]
        page["accounts"].append([balances[i], version[i]])
        page["names"].append(names[i])
        page["sent"].extend(outgoing)
        for event in outgoing:
            if len(event) == 7:
                pages[event[4] // M]["received"].append(event)
    first = deliver(board, pages, 0)
    if first != pages or first != deliver(board, pages, board.cells - 1):
        raise ArithmeticError("Receivers disagree on the delivered reports")
    return first


def run(seed, *, level=1, reverse=False):
    """Execute a registered Folio preparation with its original stream."""
    return settle(_board(level), opening(seed, level), seed=seed, reverse=reverse)
