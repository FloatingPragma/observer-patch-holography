"""Independently replay the mounted preparation and each free release."""

from collections import defaultdict


def replay(base, config, turn, control, checkpoints, reader):
    cells, root = base["cells"], base["root"]
    graph = {int(i): v for i, v in base["chart"].items()}
    stock, hand, mask, received = (dict.fromkeys(graph, 0) for _ in range(4))
    words = {u: bytearray() for u in graph}
    pages = dict.fromkeys(graph)
    for c in cells:
        for k, (target, label, amount) in reader["D"]["template"]().items():
            u = c[k]
            stock[u] = amount
            hand[u] = graph[u][0].index(c[target])
            mask[u] = label
    for i, target in base["parent"].items():
        u = int(i)
        stock[u] = int(u != root)
        hand[u] = graph[u][0].index(target)

    def issue(u):
        assert stock[u] > 1
        i = hand[u]
        v = graph[u][0][i]
        words[u].append(8 * mask[u] + i)
        stock[u] -= 1
        hand[u] = (i + 1) % 3
        return v, (graph[v][1].index(u), mask[u], pages[u])

    def accept(v, msg):
        i, label, page = msg
        words[v].append(8 * label + 3 + i)
        stock[v] += 1
        received[v] += 1
        if (mask[v] | label) == 3 and mask[v] != 3:
            pages[v] = [v, received[v]]
        mask[v] |= label
        if pages[v] is None:
            pages[v] = page

    def adjust(c, keys, delta):
        for k in keys:
            u = c[k]
            stock[u] += delta
            assert stock[u] >= 0

    def switch(c, setting):
        for k in (f"r{setting}", "g", "k0", "k1", f"r{1 - setting}"):
            accept(*issue(c[k]))
        adjust(c, ("r0", "r1", "g", "g"), -1)

    def release(stage, pair, key):
        assert max(stock.values()) == 1
        stock[cells[pair][key]] += 2
        lane = 0
        while max(stock.values()) > 1:
            pending = defaultdict(list)
            for u in words:
                if u % 2 == lane:
                    for _ in range(min(stock[u] - 1, 3)):
                        v, transfer = issue(u)
                        assert v % 2 != lane
                        pending[v].append(transfer)
            for v, incoming in pending.items():
                for msg in sorted(incoming):
                    accept(v, msg)
            lane ^= 1
        book, page = checkpoints[stage]
        assert book == {str(u): b.hex() for u, b in words.items()}
        assert page == pages[root] and received[root] == stage + 1
        return words[root][max(0, 2 * stage - 1)] // 8 == 7

    # Only the middle pair has completed its gate at the first release.
    for i, (c, bits) in enumerate(zip(cells, config, strict=True)):
        adjust(c, ("eu", "cu", "e0", "c0", "e1", "c1"), 1)
        for tag, reverse in zip(("u", "0", "1"), bits, strict=True):
            keys = ("e" + tag, "c" + tag)
            for k in keys[::-1] if reverse else keys:
                accept(*issue(c[k]))
        adjust(c, ("eu", "eu", "e0", "e1"), -1)
        if i == 1:
            adjust(c, ("k0", "k1"), 1)
            switch(c, 0)
        else:
            adjust(c, ("r0", "r1"), -1)
    assert sum(received.values()) == 23
    first = release(0, 1, "u")
    for i in (0, 2):
        c = cells[i]
        adjust(c, ("r0", "r1", "k0", "k1"), 1)
        switch(c, turn)
    second = release(1, 0, "v" if first else "u")
    release(2, 2, "v" if not control and not first and second else "u")
    return sum(received.values())


def verify(base, panel, reader):
    assert base["mount"] == panel["mount"]
    common = {}
    n = 0
    assert len(panel["trials"]) == 256
    for name, config, turn in reader["Q"]["programs"]():
        for hold in (0, 1):
            checkpoints = panel["trials"][name + str(hold)]
            assert common.setdefault(name[:2], checkpoints[0]) == checkpoints[0]
            assert common.setdefault(name, checkpoints[:2]) == checkpoints[:2]
            n += replay(base, config, turn, hold, checkpoints, reader)
    return n
