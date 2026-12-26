"""Can all the delivered copies account for the necessary surface routes?"""

from functools import cache
from itertools import product

import pytest

from .. import law
from ..fields.readings import decode
from . import delivery, reader


def paths(head, author):
    """Trace every possible sender of a fresh seal, including tied senders."""
    @cache
    def trace(node, origin):
        if not node.position:
            assert node.address == origin
            return [(origin,)]
        prior = [p for p in node.parents[1:] if origin in dict(p.fresh)]
        assert prior
        return [route + (node.address,) for p in prior for route in trace(p, origin)]

    # Include copies discarded on arrival. The same author can occur in
    # either endpoint's seal. Never switch origin when tracing a copy.
    while head.position:
        for sender in head.parents[1:]:
            for origin, packet in sender.fresh:
                if author in dict(packet):
                    for route in trace(sender, origin):
                        yield route + (head.address,)
        head = head.parents[0]


def reduce_path(author, route):
    # Base the source at the author. A copy starting at the other end
    # first crosses their common contact. Erase immediate reversals only.
    stack = [] if route[0] == author else [author]
    for v in route:
        if len(stack) >= 2 and v == stack[-2]:
            stack.pop()
        else:
            stack.append(v)
    return tuple(stack)


@pytest.mark.parametrize("offset", [1000000, 2000000])
@pytest.mark.parametrize("seed,marks,receivers", [
    (20261224, (2, 9, 11, 43, 62), (0, 7)),
    (881, (1, 11, 44, 48, 56), (2, 41)),
])
def test_all_packet_paths_still_miss_required_classes(seed, marks, receivers, offset):
    # Retrospective choices. The two readers share original writer events.
    _, logs, _, _ = law.run(1, law.opening(80, seed))
    seals = [logs[0][-1][i] for i in range(80)]
    graph = decode(seals)
    contacts = delivery.contacts(seals, graph)
    pages = delivery.release(1, seals, graph, law.opening(80, seed + offset))
    books = delivery.deliver(1, contacts, delivery.seal(pages, contacts), 2)
    heads = [books[i][-1] for i in receivers]
    common = reader.shared(*heads, comparisons=True)
    assert len(reader.pairs(common, marks)) == 10

    for head in heads:
        # Everything below comes from just this head and its parents.
        incoming = {p.address for p in head.parents[1:]}
        assert len(incoming) == 3
        for tag in marks:
            routes = list(paths(head, tag))
            origins = {p[0] for p in routes}
            assert tag in origins and len(origins) == 2
            assert all(i//2 != head.address//2 for i in origins)
            # One possible path per origin and last contact here. This
            # saturates all sends, including any possible final stop check.
            assert len(routes) == 6
            assert {(p[0], p[-2]) for p in routes} == set(product(origins, incoming))
            reduced = {reduce_path(tag, p) for p in routes}
            assert len(reduced) == 1
            if (seed, head.address, tag) == (20261224, 0, 11):
                assert reduced == {(11, 14, 13, 2, 7, 0)}

        # Same reader and rule, another tag. A seal with tied senders
        # can have multiple paths even though its payload is stored once.
        if (seed, head.address) == (20261224, 0):
            control = list(paths(head, 3))
            assert len(control) == 10
            assert len({reduce_path(3, p) for p in control}) == 4
