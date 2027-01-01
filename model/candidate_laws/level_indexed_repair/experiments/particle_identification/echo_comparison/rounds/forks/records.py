"""Follow paid contacts by ordinal, withholding a destination when requested."""
from collections import Counter
from itertools import groupby


def records(roster, books, mask=None):
    """At each turn keep the incoming and outgoing (payer, reader, ordinal) lists."""
    nodes, receives = {}, {}
    for key, word in books.items():
        u = int(key)
        if u == mask:
            continue
        near, priority = roster[key]
        sent, got = Counter(), Counter()
        index = 0
        for incoming, block in groupby(bytes.fromhex(word), key=lambda x: (x & 7) >= 3):
            ops = [x & 7 for x in block]
            assert max(ops) < 6 and len(ops) <= 2
            if incoming:
                index += 1
            ins, outs = nodes.setdefault((u, index), ([], []))
            for op in ops:
                if incoming:
                    v = priority[op-3]
                    got[v] += 1
                    edge = v, u, got[v]
                    receives[edge] = u, index
                    ins.append(edge)
                else:
                    v = near[op]
                    sent[v] += 1
                    outs.append((u, v, sent[v]))
    return nodes, receives


def trace(edge, nodes, receives, limit, mask=None):
    """Stop at a joint arrival, a hidden destination or a break in the path."""
    path = [edge[0]]
    while len(path) <= limit:
        path.append(edge[1])
        if edge[1] == mask:
            return tuple(path), edge
        event = receives.get(edge)
        if event is None:
            break
        ins, outs = nodes[event]
        if len(ins) == len(outs) == 2:
            return tuple(path), event
        if len(ins) != 1 or len(outs) != 1:
            break
        edge = outs[0]
    return None, None


def meetings(roster, books, limit=4):
    nodes, receives = records(roster, books)
    for event, (ins, outs) in nodes.items():
        if len(outs) != 2 or (event[1] and len(ins) != 2):
            continue
        (a, end), (b, other) = [trace(edge, nodes, receives, limit) for edge in outs]
        if end is not None and end == other:
            assert len(a) == len(b) and a[1] != b[1] and a[-2] != b[-2]
            yield (a, b) if a < b else (b, a)
