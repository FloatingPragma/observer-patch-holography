"""Replay both releases from the installed chart. Recompute authors of pair pages."""

from collections import defaultdict


def verify(base, lab, reader):
    cells, root = base["cells"], base["root"]
    assert lab["mount"] == base["mount"]
    chart = {int(k): v for k, v in base["chart"].items()}
    parent = {int(k): v for k, v in base["parent"].items()}
    assert len(lab["trials"]) == 64
    count = 0
    for name, config, flip in reader["Q"]["programs"]():
        if flip:
            continue
        record = lab["trials"][name[:2]]
        words = {u: bytearray() for u in chart}
        stock, hand, mask = (dict.fromkeys(chart, 0) for _ in range(3))
        page = dict.fromkeys(chart)
        credits = dict.fromkeys(chart, 0)
        for c, cfg in zip(cells, config, strict=True):
            quiet, _ = reader["BASE"]["replay"](chart, c, cfg, flip, 0)
            for k, (target, _, _) in reader["D"]["template"]().items():
                u = c[k]
                words[u].extend(quiet[k])
                issues = sum(op % 8 < 3 for op in quiet[k])
                credits[u] = len(quiet[k]) - issues
                hand[u] = (chart[u][0].index(c[target]) + issues) % 3
                stock[u] = int(k not in ("eu", "g"))
                mask[u] = 7
            mask[c["u"]] = 3 + 4 * cfg[0]
            mask[c["v"]] = 5 + 2 * cfg[1]
        for u, v in parent.items():
            stock[u] = int(u != root)
            hand[u] = chart[u][0].index(v)
        # Initially the private registers have no sealed pages. Only the
        # mask-3 page is used by the controller. Pages never choose a door.
        lane = 0
        for stage in ("before", "after"):
            if stage == "before":
                targets = [cells[k]["u"] for k in (0, 1)]
            else:
                last = "u" if page[root] == [root, 1] else "v"
                assert record["last"] == last
                targets = [cells[2][last]]
            for target in targets:
                stock[target] += 2
            while max(stock.values()) > 1:
                pending = defaultdict(list)
                for u in words:
                    if u % 2 != lane:
                        continue
                    for _ in range(min(stock[u] - 1, 3)):
                        slot = hand[u]
                        v = chart[u][0][slot]
                        assert v % 2 != lane
                        words[u].append(8 * mask[u] + slot)
                        hand[u] = (slot + 1) % 3
                        stock[u] -= 1
                        pending[v].append((chart[v][1].index(u), mask[u], page[u]))
                for v, incoming in pending.items():
                    for slot, label, copy in sorted(incoming):
                        words[v].append(8 * label + slot + 3)
                        stock[v] += 1
                        credits[v] += 1
                        joined = mask[v] | label
                        if joined != mask[v] and joined == 3:
                            assert page[v] is None
                            page[v] = [v, credits[v]]
                        mask[v] = joined
                        if page[v] is None:
                            page[v] = copy
                lane ^= 1
            assert record[stage] == {str(u): w.hex() for u, w in words.items()}
            assert record["page" if stage == "before" else "final_page"] == page[root]
        assert credits[root] == 3
        setting = "0" if record["last"] == "u" else "4"
        assert record["after"] == base["records"][name + setting]
        count += sum(credits.values())
    return count
