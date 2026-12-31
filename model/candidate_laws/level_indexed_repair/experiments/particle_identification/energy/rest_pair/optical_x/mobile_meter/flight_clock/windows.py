"""An occurrence-by-occurrence witness for arbitrary subintervals of one return."""

from collections import Counter, defaultdict


def ranks(chart, books, panel, *, after=()):
    """Integer labels for matched deliveries, built from local order only.

    Even labels place a payment at an odd receiver. Use only certified
    passages for equalities. An empty station can keep its first payment
    and receive another later with no intervening issue.
    """
    graph, waits, parity = defaultdict(list), [], {}
    for key, raw in books.items():
        u = int(key)
        doors, priority = chart[u]
        sent, heard = Counter(), Counter()
        previous = None
        for op in bytes.fromhex(raw):
            inside = op >= 3
            if inside:
                p = priority[op-3]
                heard[p] += 1
                edge = p, u, heard[p]
            else:
                v = doors[op]
                sent[v] += 1
                edge = u, v, sent[v]
            color = int((u % 2 == 0) == inside)
            assert parity.setdefault(edge, color) == color
            if previous is not None:
                # A switch of side needs one window. Consecutive issues
                # can share a window. Receipts in one must increase in slot.
                if color != parity[previous]:
                    step = 1
                else:
                    step = 2 if inside and op <= last else 0
                waits.append((previous, edge, step))
            previous, last = edge, op
    for a, b, _, _ in panel:
        graph[a].append((b, 1))
        graph[b].append((a, -1))

    # The controller may require a particular receipt before an issue.
    # Place the issue in a later window than the triggering receipt.
    for trigger, delivery in after:
        waits.append((trigger, delivery, 2 if parity[delivery] == parity[trigger] else 1))
    root, q = {}, {}
    for e in parity:
        if e in root:
            continue
        root[e], q[e] = e, parity[e]
        queue = [e]
        for a in queue:
            for b, step in graph[a]:
                if b not in root:
                    root[b], q[b] = e, q[a]+step
                    queue.append(b)
                assert root[b] == e and q[b] == q[a]+step and q[b] % 2 == parity[b]
    # Even translations preserve the incoming and outgoing windows.
    bounds = {}
    for a, b, step in waits:
        pair = root[a], root[b]
        delta = step+q[a]-q[b]
        assert delta % 2 == 0
        bounds[pair] = max(bounds.get(pair, delta), delta)
    shift = dict.fromkeys(set(root.values()), 0)
    for _ in range(len(shift)+1):
        changed = False
        for (u, v), weight in bounds.items():
            if shift[v] < shift[u]+weight:
                shift[v] = shift[u]+weight
                changed = True
        if not changed:
            break
    else:
        raise AssertionError("Incompatible intake order")
    answer = {e: q[e]+shift[root[e]] for e in q}
    assert all(answer[b] >= answer[a]+step for a, b, step in waits)
    assert all(answer[b] == answer[a]+1 for a, b, _, _ in panel)
    return answer


def certify(chart, books, panel, labels):
    """Check all affine dates at h/R = 0 and 1, in units of R/36.

    Every ordered pair is weakly ordered at both limits and strictly
    ordered at one or both. Thus it is strict throughout the open interval.
    """
    def earlier(a, b):
        assert a != b and a[0] <= b[0] and a[1] <= b[1]

    receipts = {}
    sent = {}
    for key, raw in books.items():
        u = int(key)
        doors, priority = chart[u]
        outgoing, incoming, slots = Counter(), Counter(), Counter()
        previous = None
        for op in bytes.fromhex(raw):
            if op < 3:
                v = doors[op]
                outgoing[v] += 1
                e = u, v, outgoing[v]
                k = labels[e]
                r = 36*(k//2)
                slots[k] += 1
                assert slots[k] <= 3
                if k % 2:
                    current = r+12+slots[k], r+36
                else:
                    current = r+slots[k], r
                if v != -1:
                    sent[e] = current
            else:
                p = priority[op-3]
                incoming[p] += 1
                e = p, u, incoming[p]
                k = labels[e]
                r = 36*(k//2)
                if k % 2:
                    current = r+16+4*(op-3), r+36
                else:
                    current = r+(4, 8, 8)[op-3], r+(0, 0, 36)[op-3]
                receipts[e] = current
            if previous is not None:
                earlier(previous, current)
            previous = current
    assert sent.keys() == receipts.keys()
    for e in receipts:
        earlier(sent[e], receipts[e])
    lag = {}
    for a, b, term, _ in panel:
        x, y = receipts[a], receipts[b]
        earlier(x, y)
        delay = y[0]-x[0], y[1]-x[1]
        assert lag.setdefault(term, delay) == delay
    return lag
