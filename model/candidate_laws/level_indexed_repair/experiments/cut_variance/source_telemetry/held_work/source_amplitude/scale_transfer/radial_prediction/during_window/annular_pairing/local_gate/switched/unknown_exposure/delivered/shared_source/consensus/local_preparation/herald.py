"""Send 43's decision to 4 after both original records have closed."""

from array import array

ROUTE = (43, 24, 13, 4)
CLOSER = 15


def send(rig, bank, report_count, reference_count, broken=False):
    # The code is 2 for a present original early source and 1 for a deferred source.
    # 43 learns report_count on its own clock. The intact control sets reference_count.
    code = 2 + int(report_count) - reference_count
    assert code in (1, 2)
    budget = {43: 6, 24: 6, 13: 6, CLOSER: 3, 4: 1}
    child = rig["radial"]["reserve"](bank, budget)
    rig["take"](child, budget, limit=0)
    opened = rig["point"](child)
    assert child.funding_log[4, int(opened[4])][-1] == 1
    hops = []
    for i, (home, peer) in enumerate(zip(ROUTE, ROUTE[1:])):
        if i:
            incoming = 3 + list(child.priority[home]).index(ROUTE[i - 1])
            code = sum((int(w) & 7) == incoming for w in child.words(home)[opened[home] :])
        if broken and home == 24:
            code = 0
        side = list(child.near[home]).index(peer)
        first = int(child.sent[home, side]) + 1
        before = int(child.credit[peer])
        rig["pay"](child, array("i", [home]) * (3 * code))
        assert first + code == int(child.sent[home, side]) + 1
        assert int(child.credit[peer]) == before + code
        hops.append([home, side, first, peer, before + 1, code])
    rig["pay"](child, array("i", [CLOSER]) * 3)
    received = bytes(child.words(4)[opened[4] :])
    sources = [int(child.priority[4, (w & 7) - 3]) for w in received]
    assert all(w & 7 >= 3 for w in received)
    assert sources[-1] == CLOSER and all(src == 13 for src in sources[:-1])
    return dict(at4=received.hex(), sourcesAt4=sources, hops=hops)
