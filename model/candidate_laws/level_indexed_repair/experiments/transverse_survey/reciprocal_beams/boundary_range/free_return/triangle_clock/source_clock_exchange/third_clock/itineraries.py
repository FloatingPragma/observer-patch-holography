"""Extract and verify causal itineraries through the same stationary triangle."""

from collections import defaultdict

FACE = (47, 13, 51)
SIDES = {
    (47, 13): 0, (13, 47): 0,
    (13, 51): 1, (51, 13): 1,
    (51, 47): 2, (47, 51): 2,
}
START = -1
DONE = 0


def retain(front, counts, path):
    # A path ending at this same home and face state can be used by every
    # future local issue. Dominance is valid for all nonnegative side lengths.
    if any(all(a >= b for a, b in zip(old, counts)) for old in front):
        return
    for old in [v for v in front if all(a >= b for a, b in zip(counts, v))]:
        del front[old]
    front[counts] = path


def itineraries(steps, source_pair):
    homes = defaultdict(dict)
    active = False
    for i, step in enumerate(steps):
        sender, receiver, credit = step[:3]
        if receiver == 0 and credit == source_pair[0]:
            homes[0][START] = {(0, 0, 0): ()}
            active = True
            continue
        if not active:
            continue
        for last, candidates in homes[sender].items():
            for counts, prefix in candidates.items():
                end = last
                if receiver == 47 and end == START:
                    end = 47
                if receiver in FACE and end in FACE and end != receiver:
                    c = list(counts)
                    c[SIDES[end, receiver]] += 1
                    counts = tuple(c)
                    end = receiver
                new = homes[receiver]
                retain(new.setdefault(end, {}), counts, prefix + (i,))
                if receiver == 47 and end == 47:
                    retain(new.setdefault(DONE, {}), counts, prefix + (i,))
        if receiver == 0 and credit == source_pair[1]:
            return homes[0].get(DONE, {})
    raise ValueError("Source receipts missing")


def closed_tours(steps, source_pair):
    homes = defaultdict(dict)
    active = False
    for i, step in enumerate(steps):
        sender, receiver, credit = step[:3]
        if receiver == 0 and credit == source_pair[0]:
            homes[0][START] = (0, ())
            active = True
            continue
        if not active:
            continue
        for mode, (count, prefix) in homes[sender].items():
            state = mode
            if receiver == 47 and mode in (START, 3):
                state = 0
                count += int(mode == 3)
            if state != START:
                if receiver == 13:
                    state |= 1
                elif receiver == 51:
                    state |= 2
            path = prefix + (i,)
            incumbent = homes[receiver].get(state)
            if incumbent is None or (count, -len(path)) > (incumbent[0], -len(incumbent[1])):
                homes[receiver][state] = count, path
        if receiver == 0 and credit == source_pair[1]:
            return max(homes[0].values(), key=lambda pair: (pair[0], -len(pair[1])))
    raise ValueError("Source receipts missing")


def certify(steps, indices, source_pair):
    # Read the local journal versions, independently of the search indices.
    # A later issue at the very same home preserves the earlier receipt.
    source = {s[2]: s for s in steps if s[1] == 0 and s[2] in source_pair}
    start, stop = (source[k] for k in source_pair)
    last = start
    face = []
    tickets = []
    for idx in indices:
        current = steps[idx]
        sender, receiver, credit, ticket, grant, issue, _ = current
        assert last[1] == sender and last[6] < issue
        if receiver in FACE:
            face.append((receiver, credit, grant))
        tickets.append(list(ticket))
        last = current
    assert last[1] == 0 and last[6] <= stop[6]
    first = next(i for i, t in enumerate(face) if t[0] == 47)
    final = max(i for i, t in enumerate(face) if t[0] == 47)
    visits = face[first:final + 1]
    counts = [0, 0, 0]
    for previous, following in zip(visits, visits[1:]):
        if previous[0] != following[0]:
            counts[SIDES[previous[0], following[0]]] += 1
    seen = set()
    tours = []
    for h, credit, grant in visits[1:]:
        seen.add(h)
        if h == 47 and {13, 51} <= seen:
            tours.append([credit, grant])
            seen.clear()
    return dict(sides=counts, visits=[list(v) for v in visits], tours=tours,
                tickets=tickets, sourceTickets=[list(start[3]), list(stop[3])])
