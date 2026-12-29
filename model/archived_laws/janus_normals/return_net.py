"""Janus Normals return service. Run one enabled local action at a time."""

from random import Random

from . import law
from ..janus import law as janus

network = law.network


def route(near, h):
    src = near[h][2]
    return src if near[src][0] == h else None


def signed(row):
    return network.pole(row.q, row.w)


def paired_service(own, incoming, origin, q, pole, hand):
    k = len(own)
    current = origin if not k else signed(own[-1])
    reference = signed(own[0]) if k == 2 else None
    if k == 1 and incoming is not None:
        reference, current = current, signed(incoming)
    return law.reports(current, q, pole, hand, reference, paired=True)


def settle(level, seed, hand, order=0, *, service=paired_service, prepare=law.preparation,
           challenge=None, advance=None, prefix_request=None, terminal=None):
    if not __debug__ or level not in (0, 1) or hand not in (-1, 0, 1) or order not in (0, 1, 2):
        raise ValueError("Check level, hand, order and enabled assertions")
    near = network.levels()[level][0].across.tolist()
    homes = range(len(near))
    tape = prepare(len(near), seed)
    own = [[] for _ in homes]
    inbox = [{} for _ in homes]
    books = [[] for _ in homes]
    pages, stopped, trace = {}, set(), []
    random = Random(509)

    def enabled(h):
        if h in stopped:
            return False
        if not own[h]:
            return True
        if len(own[h]) == 1:
            source = route(near, h)
            return source is None or source in inbox[h]
        if len(own[h]) == 2:
            return advance is None or h not in advance.waiting
        if not books[h]:
            return len(inbox[h]) == 3
        return all(j in stopped or len(books[j]) >= len(books[h]) for j in near[h])

    def reply(h):
        k = len(own[h])
        j = near[h][k]
        origin, offers = tape[h]
        q, pole = offers[k]
        source = route(near, h)
        incoming = inbox[h][source][0] if k and source is not None else None
        send = network.transmit
        prefix = None
        if k == 2 and prefix_request is not None:
            if advance is not None or challenge is not None:
                raise ValueError("Early prefix requires ordinary requests")
            prefix = tuple(janus.relay(level, h, j, item) for item in own[h])
            assert prefix == tuple(own[h])
            prior = own[j][0] if source is not None else prefix[0]
            q, pole = prefix_request(h, prior, prefix[1])
        if advance is not None and (h, k) in advance.early:
            request = advance.early.pop((h, k))
            if request not in (q, network.opp[q]):
                raise ValueError("Request outside the booked line")
            q = request
        elif challenge is not None and k == 2 and incoming is not None:
            request = q = challenge.last_request(h, j, q)
        else:
            request, _ = send(level, j, h, (q, 1))
        if terminal is not None and k == 2:
            x, y, pole = terminal(h, own[h], incoming, request, pole)
        elif challenge is not None and k == 1 and incoming is not None:
            if challenge.positive_tags and (incoming.y != 1 or own[h][0].y != 1):
                raise ValueError("Challenge requires two positive initial tags")
            x, y = challenge.read(h, incoming, request, pole)
        else:
            x, y = service(own[h], incoming, origin, request, pole, hand)
        a, sx = send(level, h, j, (request, x))
        b, sy = send(level, h, j, (request, y))
        back, w = send(level, j, h, (q, janus.compare(sx, sy)))
        assert a == b == request == q == back and (sx, sy, w) == (x, y, x*y)
        row = janus.Page(sx, q, sy, w)
        assert law.SIGN[signed(row)][pole[0]]*(1 if pole[1] & 1 else -1) == sx
        if prefix is None:
            prefix = tuple(janus.relay(level, h, j, item) for item in own[h])
        assert prefix == tuple(own[h]) and h not in inbox[j]
        inbox[j][h] = prefix + (row,)
        pages[h, j] = row
        own[h].append(row)
        if challenge is not None and k == 0 and route(near, j) == h:
            challenge.send(h, j, row)

    while len(stopped) < len(homes):
        ready = [i for i in homes if enabled(i)]
        assert ready
        h = random.choice(ready) if order == 2 else ready[-order]
        trace.append(h)
        if len(own[h]) < 3:
            reply(h)
        elif not books[h]:
            copies = tuple(inbox[h][j] for j in near[h])
            books[h].append({h: (tuple(own[h]), copies)})
        else:
            layer = books[h][-1].copy()
            for j in near[h]:
                slot = min(len(books[h]), len(books[j]))-1
                for author, seal in books[j][slot].items():
                    assert layer.setdefault(author, seal) == seal
            if len(layer) == len(books[h][-1]):
                assert len(layer) == len(homes)
                stopped.add(h)
            else:
                books[h].append(layer)
    assert len(pages) == 3*len(homes)
    for h in homes:
        for i, peer in enumerate(near[h]):
            assert inbox[peer][h] == tuple(own[h][:i+1])
    return pages, books, trace
