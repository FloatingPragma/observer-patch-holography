"""Audit an alternating return clock from the two native reports and from all payments."""

from collections import Counter, defaultdict, deque
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAIRS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)


def joined(fronts):
    """Count B-to-A reports. Each next one must bring back news of A."""
    result = ([0], [0])
    for side, marks in enumerate(fronts):
        assert marks == sorted(marks) and (not marks or marks[0] >= 0)
    while True:
        before = sum(map(len, result))
        for side, marks in enumerate(fronts):
            own, peer = result[side], result[1-side]
            while len(own) <= len(marks):
                m = marks[len(own)-1]
                if m >= len(peer):
                    break
                own.append(peer[m] + int(side == 0 and m > 0))
        if all(len(result[i]) == len(fronts[i])+1 for i in (0, 1)):
            return result
        if before == sum(map(len, result)):
            raise ValueError("Cycle or missing original")


def update(side, total, bit):
    """One-bit proposal. Called only on a strictly newer nonzero mark."""
    expected = bit if side == 1 else 1-bit
    return total + int(total % 2 != expected)


def local(side, marks, bits):
    total = last = 0
    values = [0]
    for mark, bit in zip(marks, bits, strict=True):
        if mark > last:
            total = update(side, total, bit)
            last = mark
        values.append(total)
    return values


def direct(tape, slot, marks):
    retained = []
    last = 0
    for op in bytes.fromhex(tape):
        if op % 8 >= 3:
            if op % 8 == 3+slot:
                last = marks[len(retained)]
            retained.append(last)
    assert len(retained) == len(marks)
    return retained


def replay(row):
    """Match working payments by ordinal. Never use a simulator date.

    Heights are lengths of alternating chains measured in B visits. They
    propagate by union of causal pasts, independently of the stamp reader.
    In parallel, attach one bit to each latest mark and check a local count.
    """
    sites = {int(k): v for k, v in row["sites"].items()}
    homes = (0, row["partner"])
    masks = {u: item[2] for u, item in sites.items()}
    todo = {u: deque(bytes.fromhex(item[3])) for u, item in sites.items()}
    pages = {u: [0]*10 for u in sites}
    height = {u: [0, 0] for u in sites}
    marks = {u: [0, 0] for u in sites}
    parity = {u: [0, 0] for u in sites}
    credit = Counter()
    queues = defaultdict(deque)
    fronts = ([], [])
    counts = ([0], [0])
    packets, wires = [], []
    last_direct = [0, 0]
    first = {u: next(x % 8 for x in todo[u] if x % 8 < 3) for u in homes}
    calls = 0
    while any(todo.values()):
        changed = False
        for u, book in todo.items():
            if not book:
                continue
            door, mask = book[0] % 8, book[0] >> 3
            if door < 3:
                v = sites[u][0][door]
                assert masks[u] == mask
                if v != row["sink"]:
                    forecast = frame = None
                    if u in homes and v in homes:
                        side = homes.index(u)
                        forecast = counts[side][-1] + int(side == 1 and credit[u] > 0)
                        frame = (first[u], last_direct[1-side])
                    queues[u, v].append((mask, tuple(pages[u]), tuple(marks[u]),
                                         tuple(height[u]), tuple(parity[u]), forecast, frame))
            else:
                assert door < 6
                v = sites[u][1][door-3]
                if not queues[v, u]:
                    continue
                sent, offered, latest, past, bits, forecast, frame = queues[v, u].popleft()
                assert sent == mask
                if u == 0:
                    packets.append((v, sent, offered, latest, frame))
                    wires.append(bits[1])
                credit[u] += 1
                union = masks[u] | sent
                if union != masks[u] and union in PAIRS:
                    pages[u][PAIRS.index(union)] = (credit[u] << 32) + u + 1
                masks[u] = union
                pages[u] = [a or b for a, b in zip(pages[u], offered, strict=True)]
                newer = [latest[s] > marks[u][s] for s in (0, 1)]
                for s in (0, 1):
                    height[u][s] = max(height[u][s], past[s])
                    if newer[s]:
                        marks[u][s], parity[u][s] = latest[s], bits[s]
                    elif latest[s] == marks[u][s]:
                        assert parity[u][s] == bits[s]
                if u in homes:
                    side = homes.index(u)
                    other = 1-side
                    # Extend the longest chain ending at the other home.
                    height[u][side] = height[u][other] + side
                    truth = height[u][side] - side
                    count = counts[side][-1]
                    if newer[other]:
                        count = update(side, count, bits[other])
                    assert count == truth
                    if forecast is not None:
                        assert forecast == truth
                        last_direct[other] = latest[other]
                        calls += 1
                    counts[side].append(count)
                    marks[u][side] = credit[u]
                    parity[u][side] = count % 2
                    fronts[side].append(marks[u][other])
            changed = True
            book.popleft()
        assert changed, "Unmatched working receipt"
    assert not any(queues.values())
    assert [pages[u] for u in homes] == row["pages"]
    assert list(fronts) == row["fronts"] and joined(fronts) == counts
    return packets, wires, counts, calls

def dose_check():
    data = run_path(str(HERE / "dose_read.py"))["load"]()
    scores = {}
    for level, dataset in data.items():
        differences = []
        calls = receipts = 0
        for row in dataset["rows"].values():
            ends = row["ends"]
            pair = ends["0"], ends["7"]
            fronts = [x["peer"] for x in pair]
            counts = joined(fronts)
            # At both homes the direct contact is the first priority.
            direct_counts = joined([direct(x["tape"], 0, x["peer"]) for x in pair])
            differences.append(counts[0][-1]-direct_counts[0][-1])
            for side, home in enumerate(("0", "7")):
                other = 1-side
                marks = fronts[side]
                bits = [counts[other][j] % 2 for j in marks]
                assert local(side, marks, bits) == counts[side]
                assert all(a >= b for a, b in zip(counts[side], direct_counts[side], strict=True))
                receipts += len(marks)
                # Compare the forecast from the issuer's count before paying
                # with the receiver's count on the matching signed receipt.
                target = int(("0", "7")[other])
                near, priority = dataset["chart"][home]
                assert priority[0] == target
                issued = []
                index = 0
                for x in bytes.fromhex(pair[side]["tape"]):
                    if x % 8 >= 3:
                        index += 1
                    elif near[x % 8] == target:
                        issued.append((index, counts[side][index]+int(side and index > 0)))
                assert index == len(marks)
                received = []
                index = 0
                for x in bytes.fromhex(pair[other]["tape"]):
                    if x % 8 >= 3:
                        index += 1
                        if x % 8 == 3:
                            received.append((fronts[other][index-1], counts[other][index]))
                assert issued == received
                calls += len(issued)
        scores[level] = (calls, receipts, min(differences), max(differences), sum(differences))
    return scores


def check_path(row, path, start, end):
    """Follow a specified causal witness, using the earliest next payment on each link."""
    def events(u):
        return [op % 8 for op in bytes.fromhex(row["sites"][str(u)][3])]

    position = [i for i, op in enumerate(events(path[0])) if op >= 3][start-1]
    for u, v in zip(path, path[1:]):
        door = row["sites"][str(u)][0].index(v)
        issuer = events(u)
        j = issuer.index(door, position+1)
        ordinal = issuer[:j+1].count(door)
        slot = 3 + row["sites"][str(v)][1].index(u)
        position = [i for i, op in enumerate(events(v)) if op == slot][ordinal-1]
    assert sum(op >= 3 for op in events(path[-1])[:position+1]) == end


def load():
    raw = (HERE / "exchange.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == "c81682e323fded66f3d58ca2477448988e693b0f48d47f367998d895cb072a3d"
    return json.loads(gzip.decompress(raw))


def main():
    data = load()
    witness = None
    for key in ("0", "26", "37"):
        row = data[key]
        packets, wires, counts, _ = replay(row)
        local_view = (packets, row["sites"]["0"], row["fronts"][0], row["pages"][0], row["fields"])
        if witness is None:
            witness = local_view
        assert local_view == witness
        assert packets[4][3] == (4, 5)
        assert wires[4] == int(key != "0")
        assert counts[0] == ([0, 1, 1, 1, 2, 3, 3, 4] if key == "0"
                             else [0, 1, 1, 1, 2, 2, 2, 3])

    check_path(data["0"], [0, 5, 8, 25, 32, 21, 22, 13, 14, 11], 4, 5)
    check_path(data["0"], [11, 14, 13, 2, 7, 8, 5, 0], 5, 5)
    calls = receipts = 0
    for seed in range(9001, 9009):
        _, _, counts, n = replay(data[str(seed)])
        calls += n
        receipts += sum(map(len, counts))-2
    assert (calls, receipts) == (3084, 9205)
    results = dose_check()
    assert results == {"2": (26222, 78586, 9, 21, 217), "3": (17420, 52176, 7, 20, 262),
                       "4": (36048, 108070, 1, 18, 97)}
    print(calls, receipts, results)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
