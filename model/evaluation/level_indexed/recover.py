"""Recover reciprocal contacts and predict ordinary level-indexed v0.1 payments."""

from operator import index


_DEBITS = tuple(bytes((s, (s+1) % 3, (s+2) % 3)) for s in range(3))
_CREDITS = tuple(bytes(3+s for s in range(3) if mask & (1 << s)) for mask in range(8))


def _check(orders, begins):
    """Check reciprocity, consecutive receipt slots and a way out of each component."""
    n = len(orders)
    slots = bytearray(n)
    exits = []
    for i, row in enumerate(orders):
        if len(row) != 3:
            raise ValueError(f"Missing debit side at {i}")
        peers = set()
        for edge in row:
            if edge is None:
                continue
            j, s = edge
            if not (0 <= j < n and 0 <= s < 3) or j in peers or begins[j] == begins[i]:
                raise ValueError(f"Invalid contact at {i}")
            if slots[j] & (1 << s) or not any(e is not None and e[0] == i for e in orders[j]):
                raise ValueError(f"Repeated slot or missing reciprocal at {i}")
            slots[j] |= 1 << s
            peers.add(j)
        if len(peers) < 3:
            exits.append(i)
    if any(mask not in (1, 3, 7) for mask in slots):
        raise ValueError("Missing or nonconsecutive working slots")
    reached = set(exits)
    for i in exits:
        for edge in orders[i]:
            if edge is not None and edge[0] not in reached:
                reached.add(edge[0])
                exits.append(edge[0])
    if len(reached) != n:
        raise ValueError("A component has no collector contact")


def recover(n, ask):
    """All preparations reset the same hands, priorities and anonymous names."""
    opening = ask("original", [3]*n)
    if n < 2 or len(opening) != n or any(not row for row in opening):
        raise ValueError("Missing opening debit")
    first, begins = zip(*opening, strict=True)
    if any(i not in range(3) for i in first) or any(type(b) is not bool for b in begins):
        raise ValueError("Invalid opening report")
    # Stock four guarantees a full first visit. Every register must have
    # a working neighbour, so only the second group starts with receipts.
    early = [i for i in range(n) if not begins[i]]
    late = [i for i in range(n) if begins[i]]
    order = [[None]*3 for _ in range(n)]
    near = [set() for _ in range(n)]

    def probe(kind, grants):
        masks = ask(kind, grants)
        if len(masks) != n or any(m is not None and (type(m) is not int or not 0 <= m < 8)
                                  for m in masks):
            raise ValueError("Invalid receipt masks")
        return masks

    def record(i, j, slot, ranks):
        # A payment appearing at one, two or three extras identifies
        # respectively the first, second or third side in the cycle.
        p, q = ((row[j] >> slot) & 1 for row in ranks)
        side = (first[i]+2-p-q) % 3
        if p > q or order[i][side] is not None:
            raise ValueError(f"Inconsistent debit sequence at {i}")
        order[i][side] = [j, slot]

    # The late group's one extra unit guarantees a first debit even
    # with an empty receipt prefix. Code zero is reserved for an absent slot.
    bits = [probe("forward", [1 if begins[i] else 3*(((i+1) >> k) & 1) for i in range(n)])
            for k in range(n.bit_length())]
    ranks = [probe("forward", [1 if b else k for b in begins]) for k in (1, 2)]
    for j in late:
        if any(row[j] is None for row in bits+ranks):
            raise ValueError(f"Missing forward marker at {j}")
        for slot in range(3):
            i = sum(1 << k for k, row in enumerate(bits) if row[j] & (1 << slot))-1
            if i < 0:
                if any(row[j] & (1 << slot) for row in ranks):
                    raise ValueError("Payment on an absent slot")
                continue
            if i >= n or begins[i] or i in near[j]:
                raise ValueError(f"Invalid payer at {j}")
            record(i, j, slot, ranks)
            near[i].add(j)
            near[j].add(i)
    if any(not 1 <= len(row) <= 3 for row in near):
        raise ValueError("Invalid working degree")

    # At most six other late payers share a recipient. Break ties in
    # anonymous order, always taking the least unused colour.
    color = {}
    for i in late:
        used = {color[k] for j in near[i] for k in near[j] if k in color}
        color[i] = next(k for k in range(7) if k not in used)
    colors = 1+max(color.values())
    for c in range(colors):
        probes = [probe("reverse", [0 if not begins[i] else k if color[i] == c else 3
                                   for i in range(n)]) for k in range(3)]
        for j in early:
            if len(near[j]) == 1:
                continue
            # At least one other payer supplies the receipt marker.
            full = (1 << len(near[j]))-1
            values = [row[j] for row in probes]
            payers = [i for i in near[j] if color[i] == c]
            if not payers:
                if values != [full]*3:
                    raise ValueError(f"Incomplete background at {j}")
                continue
            i, = payers
            if None in values:
                raise ValueError(f"Missing reverse marker at {j}")
            missing = full ^ values[0]
            if missing not in (1, 2, 4) or any(v not in (values[0], full) for v in values):
                raise ValueError(f"Ambiguous slot at {j}")
            record(i, j, missing.bit_length()-1, probes[1:])

    # A leaf cannot distinguish an empty first visit from a later receipt.
    for j in early:
        if len(near[j]) == 1:
            i, = near[j]
            if len(near[i]) != 3 or order[i].count(None) != 1:
                raise ValueError(f"Unresolved leaf at {j}")
            order[i][order[i].index(None)] = [j, 0]
    _check(order, begins)
    return first, begins, order, colors


def predict(orders, first, begins, grants):
    """Start with one resident per register and grant all extras before service."""
    n = len(orders)
    if not len(first) == len(begins) == len(grants) == n:
        raise ValueError("Different reader sets")
    _check(orders, begins)
    hand = list(map(index, first))
    stock = list(map(index, grants))
    words = [bytearray() for _ in orders]
    ready, waiting = [], []
    for i, amount in enumerate(stock):
        if amount < 0 or hand[i] not in range(3):
            raise ValueError(f"Invalid opening at {i}")
        if amount:
            (waiting if begins[i] else ready).append(i)

    while ready or waiting:
        again, inbox = [], {}
        for i in ready:
            count = min(stock[i], 3)
            stock[i] -= count
            if stock[i]:
                again.append(i)
            sent = _DEBITS[hand[i]][:count]
            hand[i] = (hand[i]+count) % 3
            words[i].extend(sent)
            for side in sent:
                edge = orders[i][side]
                if edge is not None:
                    j, slot = edge
                    inbox[j] = inbox.get(j, 0) | (1 << slot)
        # Senders and recipients are disjoint. Only the receiver's slot
        # order matters, regardless of which sender was processed first.
        for j, mask in inbox.items():
            if not stock[j]:
                waiting.append(j)
            credits = _CREDITS[mask]
            stock[j] += len(credits)
            words[j].extend(credits)
        ready, waiting = waiting, again
    return list(map(bytes, words))
