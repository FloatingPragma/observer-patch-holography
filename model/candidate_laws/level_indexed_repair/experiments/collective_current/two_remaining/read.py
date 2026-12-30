"""Recover a small moving inventory and all local counts from two doors per station."""

from collections import Counter, defaultdict, deque
import gzip
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def certify(near):
    """Check that no nonempty set of workers has just one or two exit edges."""
    tree = {-1: None}
    edges = defaultdict(list)
    assert near and -1 not in near
    for u, row in near.items():
        assert len(row) == 3
        for v in row:
            if v >= 0:
                assert v != u and near[v].count(u) == row.count(v) == 1
                if v < u:
                    continue
            else:
                assert v == -1
            index = len(edges[u])  # parallel collector edges remain distinct below
            key = (u, index)
            edges[u].append((v, key))
            edges[v].append((u, key))
    order = [-1]
    for u in order:
        for v, key in edges[u]:
            if v not in tree:
                tree[v] = key
                order.append(v)
    assert len(tree) == len(near) + 1
    branches = set(tree.values())
    tag = {}
    through = dict.fromkeys(order, 0)
    for u in near:
        for v, key in edges[u]:
            if key[0] == u and key not in branches:
                # One bit per fundamental cycle. A tree edge is marked
                # precisely for endpoints on opposite sides of its cut.
                label = 1 << len(tag)
                tag[key] = label
                through[u] ^= label
                through[v] ^= label
    for u in reversed(order[1:]):
        tag[tree[u]] = through[u]
        parent = next(v for v, key in edges[u] if key == tree[u])
        through[parent] ^= through[u]
    assert through[-1] == 0 and len(tag) * 2 == sum(map(len, edges.values()))
    if 0 in tag.values() or len(set(tag.values())) != len(tag):
        raise ValueError("A cut of size one or two is possible")


def recover(near, earlier, later):
    """Given the certified contact table and two door readings, return the least turns."""
    if len(earlier) != len(near) or len(later) != len(near) or set(earlier + later) - set("012"):
        raise ValueError("Both comparisons require one door per observer")
    excess = dict.fromkeys(near, 0)
    issued = {}
    for u, a, b in zip(sorted(near), earlier, later, strict=True):
        count = (int(b) - int(a)) % 3
        issued[u] = count
        excess[u] += count
        for i in range(count):
            v = near[u][(int(a) + i) % 3]
            if v >= 0:
                excess[v] -= 1
    # Until every inferred balance is possible, add one whole turn
    # at a deficit. No valid completion can use fewer turns there.
    pending = deque(u for u, value in excess.items() if value < 0)
    while pending:
        u = pending.popleft()
        if excess[u] >= 0:
            continue
        issued[u] += 3
        excess[u] += 3
        for v in near[u]:
            if v >= 0:
                excess[v] -= 1
                if excess[v] == -1:
                    pending.append(v)
        if excess[u] < 0:
            pending.append(u)
    return {u: n for u, n in excess.items() if n}, issued


def compare(near, earlier, later, flow, reverse, extra=None):
    """Only now unseal the payer and receiver histories."""
    inferred, issues = recover(near, earlier, later)
    start = dict(zip(sorted(near), map(int, earlier), strict=True))
    sent, received = defaultdict(list), defaultdict(list)
    counts = {}
    assert set(map(int, flow)) <= set(near)
    for u in near:
        inlets = sorted((v for v in near[u] if v >= 0), reverse=reverse)
        word = bytes.fromhex(flow.get(str(u), ""))
        out = inc = 0
        for byte in word:
            k = byte & 7
            if k < 3:
                assert k == (start[u] + out) % 3
                out += 1
                v = near[u][k]
                if v >= 0:
                    sent[u, v].append(byte >> 3)
            else:
                assert k - 3 < len(inlets)
                inc += 1
                received[inlets[k - 3], u].append(byte >> 3)
        counts[u] = (out, inc)
    assert sent == received
    truth = {u: a - b for u, (a, b) in counts.items() if a != b}
    assert all(n > 0 for n in truth.values())
    if extra is None:
        assert sum(truth.values()) == 2
    else:
        assert truth == Counter(extra)
    if sum(truth.values()) <= 2:
        assert inferred == truth
        assert all((issues[u], issues[u] - inferred.get(u, 0)) == counts[u] for u in near)
    return inferred, issues, counts


def audit(held=False):
    data = json.loads(gzip.decompress((HERE / ("second.json.gz" if held else "first.json.gz")).read_bytes()))
    assert set(data) == {"0", "1", "2", "3", "4", "202"}
    totals = Counter()
    for key, sample in data.items():
        near = {int(u): row for u, row in sample["near"].items()}
        certify(near)
        assert len(sample["cuts"]) == 2
        for i, cut in enumerate(sample["cuts"]):
            flow = {u: w for u, (_, w) in cut["tail"].items()}
            inferred, issues, counts = compare(near, cut["start"], sample["end"], flow, held)
            meetings = []
            for name, (credit, hexword) in cut["tail"].items():
                u = int(name)
                mobile = inferred.get(u, 0)
                for byte in bytes.fromhex(hexword):
                    if byte & 7 < 3:
                        mobile -= 1
                    else:
                        mobile += 1
                        credit += 1
                        if mobile == 2:
                            meetings.append((u, credit))
                    assert 0 <= mobile <= 2
                assert mobile == 0
            totals.update(issues=sum(issues.values()), receipts=sum(b for _, b in counts.values()),
                          meetings=len(meetings), active=len(flow), compared=len(near))
            print(key, i, inferred, sum(issues.values()), len(meetings), meetings[:4])
        if int(key) <= 1:
            hub = sample["hub"]
            a, b, c = near[hub]
            trials = sample["purchases"]
            menu = ([a], [b], [c], [hub, hub], [a, b], [hub] * 3, [a, b, c])
            for inputs, row in zip(menu, trials, strict=True):
                compare(near, sample["end"], row["end"], row["flow"], held, inputs)
            assert trials[-1]["end"] == trials[-2]["end"]
            assert trials[-1]["flow"] != trials[-2]["flow"]
    print(dict(totals))
    return totals


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--held"]):
        raise SystemExit("Enable assertions. Use --held for the second seed.")
    audit(bool(sys.argv[1:]))
