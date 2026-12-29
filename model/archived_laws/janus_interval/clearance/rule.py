"""Queue one disagreement, with delivery status on the two request orientations."""

from ...janus import law as janus, network
from ...janus_carry.law import field, orient, receive
from ...janus_exchange.law import settle_pages
from .. import law

REST, PAUSE, QUEUED = range(3)


def transition(phase, bit):
    if phase == REST:
        return (PAUSE, 1) if bit else (REST, 0)
    return (QUEUED if bit else REST), (2 if phase == QUEUED else 0)


def settle(level, seed, launch, code, order=0):
    start = janus.opening(network.levels()[level][0].n_homes, seed)
    memory = {}
    earlier = {}

    def write(h, r, old, heard, near):
        if not r:
            p, choices = start[h]
            choices = orient(p, choices, -1 if launch >> h & 1 else 1)
        else:
            p = law.signed(old[-1])
            targets, align = [], []
            previous = earlier.get(h, old)
            for page, j in zip(previous, near, strict=True):
                different = field(old) != field(heard[j])
                phase = memory.get((h, j), REST)
                memory[h, j], emitted = transition(phase, different)
                targets.append(-page.x if emitted else page.x)
                # The two ends use opposite roles only for the stored disagreement.
                align.append(emitted == 1 or (emitted == 2 and field(previous) > 0))
            short = (sum(a != b.x for a, b in zip(targets, previous, strict=True)) % 2 == 1)
            choices = law.questions(seed+100000*r, h, p, short, False)
            choices = orient(p, choices, targets)
            earlier[h] = old

        pages = []
        for i, (q, u) in enumerate(choices):
            if r and (network.side(p, q) > 0) != align[i]:
                q = network.opp[q]
            if r and h == 0 and not i and code >> (r-1) & 1:
                u = network.opp[u]
            page = janus.service(level, h, near[i], p, q, u)
            pages.append(page)
            p = law.signed(page)
        return tuple(pages)

    return settle_pages(level, order, write, receive)
