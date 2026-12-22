"""Recover directed comparisons from what a home receives, without scheduler times."""

from collections import deque
from hashlib import sha256
import json

from .candidate import M, MARKS, contacts, opening as preparation

ANCHOR = 6  # Home 0, tab 6.


def digest(pages):
    """SHA-256 of the entire canonical delivery, encoding one page at a time."""
    h = sha256(b"[")
    for index, page in enumerate(pages):
        if index:
            h.update(b",")
        h.update(json.dumps(page, sort_keys=True, separators=(",", ":")).encode())
    h.update(b"]")
    return h.hexdigest()


def visits_from_pages(board, pages, *, reflect=False):
    """Join both copies of each send. Return per-holder visits and one linear extension.

    Each visit stores (recipient, first word, double approvals, attempts).
    A version advances on every attempt and on each incoming payment.
    """
    peers = contacts(board)
    lines = [[] for _ in peers]
    visits = [[] for _ in peers]
    incoming = [[] for _ in pages]
    transfers = []
    if [p["home"] for p in pages] != list(range(board.cells)):
        raise ValueError("Incomplete delivery")

    def orient(i):
        return i - i % M + (-i) % M if reflect else i

    for page in pages:
        if len(page["names"]) != M or len(page["accounts"]) != M:
            raise ValueError("Missing holder")
        sent = iter(page["sent"])
        for tab, words in enumerate(page["names"]):
            i = M * page["home"] + tab
            attempts = pairs = 0
            for mask, a, b, same, destination in words:
                event = next(sent, None)
                if not event or len(event) != (7 if mask == 15 else 4):
                    raise ValueError("Missing attempt or payment")
                if event[0] != i or event[3] != mask or not 0 <= mask < 16:
                    raise ValueError("Attempt and word disagree")
                if not (
                    -1 <= a < M
                    and -1 <= b < M
                    and (a >= 0) == bool(mask & 1)
                    and (b >= 0) == bool(mask & 2)
                    and same == int(a == b >= 0)
                ):
                    raise ValueError("Invalid ticket names")
                if not visits[orient(i)] and mask != 15:
                    raise ValueError("A holder's first attempt must pay")
                if attempts == 0:
                    start, balance, first = event[1], event[2], mask
                if event[1] != start + attempts or event[2] != balance or balance <= 0:
                    raise ValueError("Visit interrupted or unfunded")
                attempts += 1
                pairs += (mask & 3) == 3
                if mask != 15:
                    if destination != -1:
                        raise ValueError("A refusal has a destination")
                    continue
                j, version, prior = event[4:]
                if j != destination or j not in peers[i]:
                    raise ValueError("Invalid destination")
                incoming[j // M].append(event)
                k = len(transfers)
                transfers.append((orient(i), orient(j)))
                lines[i].append((start, event[1], k, balance, -1))
                lines[j].append((version, version, k, prior, 1))
                visits[orient(i)].append((orient(j), first, pairs, attempts))
                attempts = pairs = 0
            if attempts:
                raise ValueError("Unfinished visit")
        if next(sent, None) is not None:
            raise ValueError("Unmatched outgoing records")
    if any(p["received"] != events for p, events in zip(pages, incoming, strict=True)):
        raise ValueError("Payment copies disagree")

    # Both local version lines determine the opening. Use a total order only
    # to traverse the lines. Later time bounds follow send -> receipt alone.
    children = [[] for _ in transfers]
    degree = [0] * len(transfers)
    for i, line in enumerate(lines):
        balance, end = pages[i // M]["accounts"][i % M]
        prev = None
        version = 0
        for start, stop, k, prior, change in sorted(line):
            if start != version + 1 or prior != balance:
                raise ValueError("Broken version or balance chain")
            version = stop
            balance += change
            if prev is not None:
                children[prev].append(k)
                degree[k] += 1
            prev = k
        if balance or version != end:
            raise ValueError("Incomplete settlement")

    active, held = deque(), deque()

    def enqueue(k):
        target = held if transfers[k][0] % M in MARKS else active
        target.append(k)

    for k, count in enumerate(degree):
        if not count:
            enqueue(k)
    opening = [0] * len(peers)
    route = []
    clearing = True
    while active or held:
        if not active:
            clearing = False
        k = active.popleft() if active else held.popleft()
        i, j = transfers[k]
        route.append((i, j))
        if clearing:
            opening[i] += 1
        for child in children[k]:
            degree[child] -= 1
            if not degree[child]:
                enqueue(child)
    if len(route) != len(transfers):
        raise ValueError("Cyclic version order")
    return visits, route, opening


def anchor_cuts(visits, route, opening):
    """First 12 and 24 new first-word fourth approvals at 0:6."""
    anchors = []
    ticks, rank = 0, opening[ANCHOR]
    for k in range(sum(opening), len(route)):
        if route[k][0] == ANCHOR:
            if visits[ANCHOR][rank][1] & 8:
                ticks += 1
                if ticks in (12, 24):
                    anchors.append(k)
            rank += 1
            if ticks == 24:
                break
    if len(anchors) != 2:
        raise ValueError("The clock at 0:6 did not reach both readings")

    cuts = [(opening, opening)]
    for anchor in anchors:
        # A needed receipt forces its sender, never the reverse.
        low = opening.copy()
        needed = {ANCHOR}
        for k in range(anchor, sum(opening) - 1, -1):
            i, j = route[k]
            if i in needed or j in needed:
                needed.add(i)
                low[i] += 1
        # Exclude the strict future of this send. Future receipts propagate
        # along the recipient's line only from the moment they arrive.
        high = [0] * len(opening)
        future = set()
        for k, (i, j) in enumerate(route):
            if i not in future:
                high[i] += 1
            if k == anchor:
                future.add(ANCHOR)
            if i in future:
                future.add(j)
        if any(a > b for a, b in zip(low, high, strict=True)):
            raise ValueError("Inconsistent opening and anchor")
        cuts.append((low, high))
    return cuts


def _maximum(weights, requires):
    """Maximum signed sum with unit gains, unit costs and closed prerequisites.

    A gain conflicts with leaving a required cost out. The minimum number
    of forfeited gains plus accepted costs equals a maximum bipartite
    matching. 'requires' contains all ancestors, including indirect ones.
    """
    matched = {}

    def augment(i, seen):
        for j in range(i):
            if weights[j] > 0 or not (requires[i] >> j & 1) or j in seen:
                continue
            seen.add(j)
            if j not in matched or augment(matched[j], seen):
                matched[j] = i
                return True
        return False

    for i, weight in enumerate(weights):
        if weight > 0:
            augment(i, set())
    return weights.count(1) - len(matched)


def elapsed(visits, route, cuts):
    """Sharp bounds on total extra first-hand ticks on 9 over 5, homes 1 onward."""
    n = len(visits)
    rank = [0] * n
    # Store only the variable remote ticks in each endpoint's directed past.
    past = [[0] * n for _ in range(2)]
    required, weights = [], []
    fixed = 0
    for i, j in route:
        if i >= M and i % M in (5, 9) and visits[i][rank[i]][1] & 1:
            direction = 1 if i % M == 9 else -1
            # Inclusion at 12 also requires inclusion at 24. Process the
            # later copy first so both that copy and its ancestors are known.
            for t in (1, 0):
                low, high = cuts[t + 1]
                weight = direction if t else -direction
                if rank[i] < low[i]:
                    fixed += weight
                elif rank[i] < high[i]:
                    required.append(past[t][i] | past[1][i])
                    past[t][i] |= 1 << len(weights)
                    weights.append(weight)
        rank[i] += 1
        for layer in past:
            layer[j] |= layer[i]

    return [
        fixed - _maximum([-w for w in weights], required),
        fixed + _maximum(weights, required),
    ]


def brackets(visits, route, cuts):
    """Count remote sends between the anchors with both directed links to 0:6."""
    ticks = [0]
    for _, mask, _, _ in visits[ANCHOR]:
        ticks.append(ticks[-1] + (mask >> 3))
    left, right = (low[ANCHOR] for low, _ in cuts[1:])
    # Carry the latest anchor ancestor forward, and the earliest anchor
    # descendant backward. Only A's own sends stamp a new rank.
    past = [0] * len(visits)
    earlier = []
    for i, j in route:
        if i == ANCHOR:
            past[i] += 1
        earlier.append(past[i])
        past[j] = max(past[i], past[j])
    later = [len(ticks)] * len(visits)
    total = same = 0
    for (i, j), before in zip(reversed(route), reversed(earlier), strict=True):
        if i == ANCHOR:
            later[i] = before
        else:
            later[i] = min(later[i], later[j])
        if i >= M and i % M in (5, 9) and before >= left and later[i] <= right:
            total += 1
            same += ticks[before] == ticks[later[i]]
    return {"remote_sends": total, "same_tick": same}


def compare(board, pages, seed):
    """Measure the four Level 1 examples after delivery to the reading home."""
    from .distance import bounds

    if board.cells != 80:
        raise ValueError("The registered comparison uses 80 homes")
    balances = [value for page in pages for value, _ in page["accounts"]]
    if balances != preparation(seed, level=1):
        raise ValueError("Delivery does not match the registered opening")
    visits, route, opening = visits_from_pages(board, pages, reflect=seed == 20270712)
    cuts = anchor_cuts(visits, route, opening)
    return {
        "pages_sha256": digest(pages),
        "attempts": sum(len(page["sent"]) for page in pages),
        "payments": len(route),
        "anchor_visit_counts": [lo[ANCHOR] for lo, _ in cuts],
        "tick_difference_total": elapsed(visits, route, cuts),
        "remote_homes": len(pages) - 1,
        "brackets": brackets(visits, route, cuts),
        "distance_thousandths": bounds(seed, visits, cuts),
    }
