"""Local field and reserve readings for a bounded path between adjacent contacts."""

from itertools import product

import numpy as np

from ..work import rule


def capacities(size, offers=1):
    """Include the donor edge. Keep one unit of reserve even at the largest field."""
    seats = 4*size-2
    limits = [1+9*offers**2]
    for j in range(2*size-2):
        left = 2*(j+1)
        for relay in range(2-j % 2):
            bounds = []
            for added in range(offers+1):
                k = 2*(size-1)+added
                for used in (max(0, k-seats+left), min(k, left)):
                    bounds.append(3*(added+2*((j+1)//2)+relay-used))
            limits.append(max(x*x for x in bounds)+1)
    return np.array(limits)


def records(book, added, f):
    """Return all spine fields starting at R, the local tails and the edge at each home."""
    tip = book.occupied[:, 1::2]
    filled = np.arange(book.contacts) % 2
    tails = 3*tip+np.where(filled, -3-f, f)
    current = np.full(len(tip), 3*added)
    trunk = [current]
    indices = []
    for j in range(book.contacts):
        indices.append(len(trunk)-1)
        # Complementary exterior charges are at the home and its tip.
        exterior = -f if j % 2 else f
        if not np.all(tails[:, j]+3*filled[j]-3*tip[:, j] == exterior):
            raise ValueError("Tip boundary changed")
        current = current-3*book.occupied[:, 2*j]-tails[:, j]+exterior
        if j+1 < book.contacts:
            trunk.append(current)
            if not j % 2:
                current = current+3
                trunk.append(current)
    if np.any(current):
        raise ValueError("The right end needs an extra supply")
    return np.column_stack(trunk), tails, indices


def check_exchange(fields, total):
    """A positive balance on both ends of a transition enables the extra booking."""
    for f in np.unique(fields).tolist():
        sent = rule.exchange(5, 0, f, total-f*f)
        t = sent.term
        if not sent.admitted or min(sent.reserve, total-f*f) <= 0 or t.flux != f+3:
            raise ValueError("A local transfer lacks a positive reserve")
        undo = rule.exchange(t.left, t.right, t.flux, sent.reserve)
        if (undo.term.left, undo.term.right, undo.term.flux, undo.reserve) != (
                5, 0, f, total-f*f):
            raise ValueError("The link failed to reverse")


def path_orders():
    """Find a one-write ordering for every vacancy pattern on paths up to four edges."""
    count = 0
    for length in range(1, 5):
        for middle in product((0, 5), repeat=length-1):
            w = [5, *middle, 0]
            done = []
            while len(done) < length:
                for i in range(length):
                    if i not in done and w[i:i+2] == [5, 0]:
                        w[i:i+2] = [0, 5]
                        done.append(i)
                        break
                else:
                    raise ValueError("Order blocked")
            if w != [0, *middle, 5]:
                raise ValueError("A relay was changed")
            count += 1
    return count


def audit(size, f, offers=1):
    from .words import Book

    cap = capacities(size, offers)
    books = [Book(size, added, offers) for added in range(offers+1)]
    shortest = cap.copy()
    injections = 0
    for a, b in zip(books, books[1:]):
        trunk, tail, _ = records(a, a.added, f)
        extra, more, _ = records(b, b.added, f)
        free = a.occupied[:, 0] == 0
        target = b.labels[a.words[free]+1]
        check_exchange(trunk[free, 0], int(cap[0]))
        if (np.any(extra[target, 0] != 3*b.added) or np.any(extra[target, 1:] != trunk[free, 1:])
                or np.any(more[target] != tail[free])):
            raise ValueError("Injection changed a remote field")
        shortest = np.minimum(shortest, (cap-np.vstack([trunk, extra])**2).min(axis=0))
        injections += len(target)
    if np.any(shortest != 1):
        raise ValueError("Unsafe or excessive edge allocation")
    written = 1
    moves = 0
    disabled = np.zeros(len(cap), dtype=int)
    disabled[0] = len(target)
    for added, book in enumerate(books):
        spine, tails, loc = records(book, added, f)
        for j in range(book.contacts):
            for offset in (0, 1, 2):
                start, end = 2*j+(offset == 2), 2*j+1+offset
                if end >= book.occupied.shape[1]:
                    continue
                use = (book.occupied[:, start] == 1) & (book.occupied[:, end] == 0)
                dest = book.labels[book.words[use] ^ (1 << start) ^ (1 << end)]
                delta = np.zeros(spine.shape[1], dtype=int)
                tail_delta = np.zeros(book.contacts, dtype=int)
                if offset:
                    for k in range(loc[j]+1, loc[j+1]+1):
                        delta[k] = 3
                        check_exchange(spine[use, k], int(cap[k]))
                        disabled[k] += int(np.sum(np.maximum(spine[use, k]**2,
                                                             spine[dest, k]**2) == cap[k]-1))
                if offset == 0:
                    tail_delta[j] = 3
                if offset == 2:
                    tail_delta[j:j+2] = (-3, 3)
                if (np.any(spine[dest]-spine[use] != delta)
                        or np.any(tails[dest]-tails[use] != tail_delta)):
                    raise ValueError("Nonlocal electric write")
                written = max(written, np.count_nonzero(delta)+np.count_nonzero(tail_delta))
                moves += len(dest)
    return dict(capacity=cap.tolist(), total=int(cap.sum()), disabled=disabled.tolist(),
                words=sum(len(b.words) for b in books), injections=injections, pairs=moves,
                max_writes=int(written), patterns=path_orders())
