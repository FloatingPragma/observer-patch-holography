"""Independent replay from the local chart and two conditional decisions."""

from collections import defaultdict


def verify(lab, saved, reader):
    cells, root, device = lab["cells"], lab["root"], reader["D"]
    assert lab["mount"] == saved["mount"] and len(saved["trials"]) == 64
    chart = {int(k): v for k, v in lab["chart"].items()}
    parent = {int(k): v for k, v in lab["parent"].items()}
    count = 0
    for name, config, flip in reader["Q"]["programs"]():
        if flip:
            continue
        trials = saved["trials"][name[:2]]
        assert len(trials) == 8
        for request in range(8):
            record = trials[str(request)]
            words = {u: bytearray() for u in chart}
            stock, hand, mask = (dict.fromkeys(chart, 0) for _ in range(3))
            for c in cells:
                for k, (target, label, amount) in device["template"]().items():
                    u = c[k]
                    hand[u] = chart[u][0].index(c[target])
                    mask[u] = label
                    stock[u] = amount + int(k in device["SUPPLY"])
            for u, v in parent.items():
                stock[u] = int(u != root)
                hand[u] = chart[u][0].index(v)

            def pay(u):
                assert stock[u] > 1
                slot = hand[u]
                v = chart[u][0][slot]
                words[u].append(8 * mask[u] + slot)
                hand[u] = (slot + 1) % 3
                stock[u] -= 1
                return v, chart[v][1].index(u), mask[u]

            def receive(v, slot, payload):
                words[v].append(8 * payload + slot + 3)
                stock[v] += 1
                mask[v] |= payload

            def grant(u):
                stock[u] += 2
                receive(*pay(u))
                receive(*pay(u))

            for i, (c, cfg) in enumerate(zip(cells, config, strict=True)):
                # The three sources are disjoint before ordinary service.
                write, gate = device["schedule"](cfg, 0)
                for k in write:
                    receive(*pay(c[k]))
                u, v = c["u"], c["v"]
                (first,) = words[u]
                assert first % 8 >= 3 and first // 8 in (3, 7)
                if (first // 8 == 7) == bool(request & (1 << i)):
                    grant(u)
                for k in gate:
                    receive(*pay(c[k]))
                senders = [chart[v][1][op % 8 - 3] for op in words[v]]
                assert senders in ([c["g"]], [u, c["g"]])
                if senders == [c["g"]]:
                    grant(v)
                for k in device["RETIRE"]:
                    assert stock[c[k]] > 0
                    stock[c[k]] -= 1
            assert sum(map(len, words.values())) == 78 and not words[root]
            assert record["ready"] == {str(u): w.hex() for u, w in words.items()}
            lane = 0
            while max(stock.values()) > 1:
                pending = defaultdict(list)
                for u in words:
                    if u % 2 != lane:
                        continue
                    for _ in range(min(stock[u] - 1, 3)):
                        v, slot, label = pay(u)
                        assert v % 2 != lane
                        pending[v].append((slot, label))
                for v, incoming in pending.items():
                    for slot, label in sorted(incoming):
                        receive(v, slot, label)
                lane ^= 1
            assert record["after"] == {str(u): w.hex() for u, w in words.items()}
            assert sum(op % 8 >= 3 for op in words[root]) == 3
            count += sum(op % 8 >= 3 for w in words.values() for op in w)
    return count
