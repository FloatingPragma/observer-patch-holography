"""Verify the product assays and recover each original from bilateral native words."""

from collections import Counter, defaultdict
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CHARGE = HERE.parents[2] / "charge"
helpers = runpy.run_path(str(CHARGE / "transfer/check.py"))
book, panel, calibrate = (helpers[k] for k in ("book", "panel", "calibrate"))


def reading(row, reference, roster, group, marking, weights, offsets):
    s, u, t = group[:3]
    (x,) = set(roster[str(u)][0]) - {s, t}
    cold = panel(reference["cold"], roster, Counter(), Counter())
    stock = Counter({a: n for a, (n, _) in cold.items()})
    stock.update(reference["grants"])
    hand = {a: h for a, (_, h) in cold.items()}
    bits = {
        "live": (1, 2, 4, 8),
        "swap": (1, 4, 2, 8),
        "no-U": (0, 2, 4, 8),
        "quiet": (0, 0, 0, 8),
    }[marking]
    masks = defaultdict(int, zip((u, s, x, t), bits))
    pages, words = defaultdict(dict), defaultdict(list)
    credits, traffic = Counter(), Counter()
    snapshots = {}
    for j, frame in enumerate(row["frames"], 1):
        issues, receipts = {}, []
        for key, data in frame.items():
            a = int(key)
            doors, payers = roster[key]
            for w in bytes.fromhex(data):
                op, mask = w % 8, w >> 3
                assert op < 6
                words[a].append(w)
                if op < 3:
                    v = doors[op]
                    assert op == hand[a] and stock[a] >= 2 and mask == masks[a]
                    assert (a, v) not in issues
                    issues[a, v] = (mask, pages[a].copy())
                    traffic[a, v] += 1
                    stock[a] -= 1
                    hand[a] = (op + 1) % 3
                else:
                    receipts.append((payers[op - 3], a, mask))
        assert {v for v, _ in issues}.isdisjoint(a for _, a, _ in receipts)
        assert Counter((v, a) for v, a, _ in receipts) == Counter(issues.keys())
        for v, a, mask in receipts:
            offered, prior = issues[v, a]
            assert offered == mask
            stock[a] += 1
            credits[a] += 1
            merged = masks[a] | offered
            if masks[a] != merged and merged.bit_count() == 2:
                assert str(merged) not in pages[a]
                pages[a][str(merged)] = [a, credits[a]]
            masks[a] = merged
            for key, original in prior.items():
                pages[a].setdefault(key, original)
        for label, a, limit in (("U", u, 2), ("T", t, 1)):
            if label in snapshots or credits[a] != limit:
                continue
            result = row["stops"][label]
            assert (j, words[a], masks[a], pages[a]) == (
                result["frame"],
                list(bytes.fromhex(result["words"])),
                result["mask"],
                result["pages"],
            )
            inventory = {
                v: (n * weights.get(v, 0) + offsets.get(v, (0, 0, 0))[hand[v]]) % 3
                for v, n in stock.items()
            }
            if label == "U":
                targets = roster[str(u)][0]
                counts = Counter()
                for i, (cost, v, source_clock, receiving_clock, send, get) in enumerate(
                    result["prices"]
                ):
                    k = send % 8
                    assert k == (hand[u] + i) % 3 and targets[k] == v
                    assert (
                        source_clock == 2
                        and receiving_clock == credits[v] + counts[v] + 1
                    )
                    assert send >> 3 == get >> 3 == masks[u]
                    assert roster[str(v)][1][get % 8 - 3] == u
                    assert cost == max(0, 2 - stock[u] + i)
                    counts[v] += 1
                assert len(counts) == 3
            snapshots[label] = (stock.copy(), hand.copy(), inventory, traffic.copy())
    assert snapshots.keys() == row["stops"].keys()
    # The original ordinary service can order simultaneous intakes differently,
    # but total tickets on every directed edge agree, including their endpoints.
    original = Counter()
    for cut in reference["cuts"]:
        for key, word in cut["entries"].items():
            for op in bytes.fromhex(word):
                if op < 3:
                    original[int(key), roster[key][0][op]] += 1
    assert original == traffic
    return snapshots


def main():
    prior = book(HERE.parent / "books.json.gz")
    weights, offsets = calibrate(book(CHARGE / "books.json.gz"))
    scheduled = book(HERE / "books.json.gz")
    free = book(HERE / "free-books.json.gz")
    assert len(scheduled["cases"]) == 224 and len(free["cases"]) == 24
    assert scheduled["guides"] == free["guides"] == prior["guides"]
    exposures = scheduled["cases"] | free["cases"]
    snapshots = {}
    summary = Counter()
    for key, row in exposures.items():
        guide, priority, rest, mode, order, marking = key.split("/")
        i, p, occupied = int(guide), int(priority), int(rest)
        group = prior["guides"][i]
        s, u, t = group[:3]
        roster = prior["rosters"][p]
        (x,) = set(roster[str(u)][0]) - {s, t}
        archive = free if order == "free" else scheduled
        assert all(roster[k] == v for k, v in archive["rosters"][p].items())
        reference = prior["cases"][f"{i}/{p}/{rest}/{mode}"]
        snapshot = reading(row, reference, roster, group, marking, weights, offsets)
        snapshots[key] = snapshot
        assert (len(row["statuses"]) == 0) == (order == "free")
        if order != "free":
            dose = Counter(reference["grants"])
            budgets = {s: max(0, occupied + dose[s] - 1), x: max(0, dose[x] - 1)}
            requests = [s] * 3 + [x] * 2 if order == "SX" else [x] * 2 + [s] * 3
            for v, status in zip(requests, row["statuses"], strict=True):
                assert status == (0 if budgets[v] else 8)
                budgets[v] = max(0, budgets[v] - 1)
        if mode != "both":
            assert bool(snapshot) == (mode == "less-S" and bool(occupied))
            if snapshot:
                assert row["stops"]["T"]["pages"] == {"5": [u, 1]}
            continue
        at_u, at_t = row["stops"]["U"], row["stops"]["T"]
        assert at_u["prices"][0][1] == (s if occupied else t)
        assert [v for cost, v, *_ in at_u["prices"] if cost == 0] == (
            [s, t] if occupied else [t]
        )
        assert at_t["frame"] > at_u["frame"]
        (word,) = bytes.fromhex(at_t["words"])
        assert roster[str(t)][1][word % 8 - 3] == u
        first_was_s = bool(occupied) and (
            order == "SX"
            or (
                order == "free"
                and ((p == 0 and i in (2, 4, 5)) or (p == 1 and i in (0, 1, 3)))
            )
        )
        if marking in ("live", "swap"):
            tag_s, tag_x = (2, 4) if marking == "live" else (4, 2)
            expected = {str(1 | (tag_s if first_was_s else tag_x)): [u, 1]}
            assert at_u["pages"] == at_t["pages"] == expected and word >> 3 == 7
            summary[marking, order, occupied, first_was_s] += 1
        elif marking == "no-U":
            assert at_u["pages"] == at_t["pages"] == {"6": [u, 2]} and word >> 3 == 6
        else:
            assert not at_u["pages"] and not at_t["pages"] and word >> 3 == 0

    for i, (s, u, *_rest) in enumerate(prior["guides"]):
        for p in (0, 1):
            for occupied in (0, 1):
                first = f"{i}/{p}/{occupied}/both"
                reference = snapshots[f"{first}/SX/live"]["U"]
                for o in ("SX", "XS", "free"):
                    assert snapshots[f"{first}/{o}/live"]["U"] == reference
            vacant = snapshots[f"{i}/{p}/0/both/SX/live"]["U"]
            full = snapshots[f"{i}/{p}/1/both/SX/live"]["U"]
            assert {
                a: full[0][a] - vacant[0][a]
                for a in full[0]
                if full[0][a] != vacant[0][a]
            } == {u: 1}
            assert {
                a: (full[2][a] - vacant[2][a]) % 3
                for a in full[2]
                if full[2][a] != vacant[2][a]
            } == {u: weights[s]}
    assert summary["live", "SX", 1, True] == summary["live", "XS", 1, False] == 12
    assert summary["live", "free", 1, True] == summary["live", "free", 1, False] == 6
    assert summary["live", "free", 0, False] == 12
    print(
        "224 scheduled trials and 24 autonomous controls; all bilateral words and first-copy pages verified."
    )
    print(
        "T distinguishes 12/12 occupied–vacant pairs with S scheduled first, 0/12 with X first, and 6/12 autonomous."
    )
    print(
        "For the occupied product, both orders give identical holdings, ready doors, signed inventories and edge counts at U's credit 2."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
