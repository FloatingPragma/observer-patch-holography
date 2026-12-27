"""Janus Scatter. Reversible contact service using the six second signs."""

from math import prod
from random import Random

from ..janus import network
from ..janus_exchange.law import settle_pages
from ..janus_turn import law as turn
from .repair import walk


def rotate(values, shift):
    return [values[(k-shift) % 3] for k in range(3)]


def read(word):
    route, *pages = word
    if not route:
        return [page.y for page in pages]
    a = [page.y for page in pages[::2]]
    return rotate([b.y * a[i] * prod(a) for i, b in enumerate(pages[1::2])], -route)


def tag(word, k):
    """Use only on an occupied contact. Read the pair addressed by its second page."""
    delta = word[0]
    return word[1+k].x if not delta else word[1+2*((k+delta) % 3)].y


def alternate(incoming):
    """0 is empty. The two other values are the tags of occupied contacts."""
    tags = [b for b in incoming if b]
    shift = tags[0] if len(tags) == 1 else -1
    return rotate([-b for b in incoming], shift)


def settle(level, seed, rule="scatter", mark=-2, order=0, *, negatives=None):
    """mark=-2 draws ordinary signs, -1 sets all positive, 0 or 1 marks one."""
    if mark not in (-2, -1, 0, 1) or (rule != "scatter" and mark != -2):
        raise ValueError("Invalid preparation")
    if negatives is not None:
        if rule == "free" or mark != -2 or level not in (0, 1):
            raise ValueError("Invalid launch preparation")
        if any(k not in range((60, 240)[level]) for k in negatives):
            raise ValueError("Invalid launch list")
    elif mark != -2:
        negatives = () if mark == -1 else (mark,)
    if rule == "free":
        return turn.settle(level, seed, order=order)
    coupled = rule in ("echo", "relay", "agreement")
    if not coupled and rule not in ("scatter", "fixed", "reset", "routed", "alternating"):
        raise ValueError("Invalid rule")
    near = network.levels()[level][0].across.tolist()
    tapes = [Random(f"Janus turn/{seed}/{h}") for h in range(len(near))]
    votes = {}
    older = {}

    def write(h, r, old, heard, neighbours):
        rng = tapes[h]

        def send(k, q, y, w):
            return turn.service(level, h, neighbours[k % 3], q, y, w)

        if not r:
            pages = []
            for i in range(3):
                q, w, y = rng.randrange(12), turn.bit(rng), turn.bit(rng)
                if negatives is not None:
                    y = -1 if 3*h+i in negatives else 1
                pages.append(send(i, q, y, w))
            return (0, *pages)

        back = [(heard[j], near[j].index(h)) for j in neighbours]
        u = [read(word)[k] for word, k in back]
        tags = None
        if coupled or rule == "alternating":
            tags = alternate([tag(word, k) if sign < 0 else 0
                              for sign, (word, k) in zip(u, back, strict=True)])
            v = [-1 if b else 1 for b in tags]
        else:
            v = rotate(u, 1 if rule == "fixed" or sum(u) > 0 else -1)
        incoming = [turn.active(word, k) for word, k in back]
        ps = [turn.direction(page) for page in incoming]
        if coupled:
            turns = [word[0] or 1 for word, _ in back]
            latest, prior = old[0] or 1, older.get(h, 1)
            older[h] = latest
            if rule == "agreement":
                delta = prior if len(set(turns)) == 1 and prod(u) > 0 else -prior
            else:
                delta = prod(u)*prod(turns)
                if rule == "echo":
                    delta *= prior*latest
            pairs = walk.pairs(level, h, neighbours, delta, ps, v, rng, tags)
            return (delta, *(page for pair in pairs for page in pair))
        if r > 1:
            delta = votes[h]
        elif rule in ("routed", "alternating"):
            delta = prod(u)
        else:
            delta = turn.orientation(*ps) or prod(u)
        if rule in ("reset", "routed", "alternating"):
            pairs = list(walk.pairs(level, h, neighbours, delta, ps, v, rng, tags))
            if rule in ("routed", "alternating"):
                tally = sum(b.y for _, b in pairs)
            else:
                tally = sum(turn.orientation(turn.direction(b), turn.direction(a), p) or b.y
                            for p, (a, b) in zip(ps, pairs, strict=True))
            votes[h] = 1 if tally > 0 else -1
            return (delta, *(page for pair in pairs for page in pair))
        first, second = [], []
        for i, p in enumerate(ps):
            request, flag = turn.compare(rng, p, None, 1)
            a = send(i+delta, *request)
            first.append(a)
            other, _ = turn.compare(rng, turn.direction(a), p if flag else None, 1)
            second.append(other)

        mask = prod(a.y for a in first)
        tally = 0
        pages = []
        for i, (q, _, w) in enumerate(second):
            a = first[i]
            b = send(i-delta, q, v[(i-delta) % 3]*a.y*mask, w)
            pages.extend((a, b))
            tally += turn.orientation(turn.direction(b), turn.direction(a), ps[i]) or b.y
        votes[h] = 1 if tally > 0 else -1
        return (delta, *pages)

    return settle_pages(level, order, write, turn.receive)
