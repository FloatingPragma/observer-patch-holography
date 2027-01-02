"""Replay the frozen two-clock test. Python standard library, no simulator imports."""

from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SPEC = json.loads((HERE / "PREREG.json").read_bytes())
U = tuple(SPEC["preparation"]["contacts"])
PORT = dict(
    zip(
        U,
        (
            (42, 42, 8),
            (19, 21, 3),
            (42, 38, 8),
            (23, 21, 42),
            (40, 10, 38),
            (23, 42, 3),
            (8, 10, 42),
            (42, 42, 23),
        ),
        strict=True,
    )
)
DIGEST = "c2c2caf7c989869e520a44dc8f85ad4f2630e17f2c020f5f487071232a55e102"


def peers(pr):
    return {
        u: sorted((v for v in ports if v != 42), reverse=pr)
        for u, ports in PORT.items()
    }


def exercise(pr, j, marked, arm, relay=True):
    order = peers(pr)
    h = dict(zip(U, SPEC["preparation"]["initial_hands"], strict=True))
    if j:
        loc = U[(j - 1) // 2]
        h[loc] = (h[loc] + 1 + (j - 1) % 2) % 3
    bits = {u: {} for u in U}
    if marked:
        bits[19][1] = []
        bits[40][2] = []
    credit = Counter()
    debit = Counter()
    pending = Counter()
    words = []
    ties = []
    parity = 0
    for site in SPEC["purchases"].get(arm, [None] * 6):
        assert not +pending
        if site is None:
            pending.update({3: 52, 10: 52})
        else:
            pending[site] = 104
        notes = {u: bytearray() for u in U}
        # Two quiet half-visits preserve the lane for the next purchase.
        while +pending:
            inbox = defaultdict(dict)
            for u in U:
                if u % 2 != parity:
                    continue
                for _ in range(min(pending[u], 3)):
                    slot = h[u]
                    v = PORT[u][slot]
                    pending[u] -= 1
                    debit[u] += 1
                    h[u] = (slot + 1) % 3
                    tag = {b: path for b, path in bits[u].items() if relay or not path}
                    notes[u].append(8 * sum(tag) + slot)
                    if v != 42:
                        inbox[v][u] = (debit[u], tag)
            for v, batch in inbox.items():
                for b in (1, 2):
                    if b not in bits[v] and sum(b in t for _, t in batch.values()) > 1:
                        ties.append((b, v))
                for slot, u in enumerate(order[v]):
                    if u not in batch:
                        continue
                    issue, tag = batch[u]
                    credit[v] += 1
                    pending[v] += 1
                    notes[v].append(8 * sum(tag) + 3 + slot)
                    for b, path in tag.items():
                        bits[v].setdefault(b, path + [[u, issue, v, credit[v]]])
            parity = 1 - parity
        words.append([bytes(notes[u]).hex() for u in U])
    out = []
    for b, v in [(1, 40), (2, 19)]:
        path = bits[v].get(b)
        out.append(
            {
                "path": path,
                "ties": [
                    x
                    for bit, x in ties
                    if bit == b and path and x in {h[2] for h in path}
                ],
            }
        )
    return words, out


def read(pr, words):
    """Return all signed contacts and the selected cumulative event indices."""
    order = peers(pr)
    books = {u: [] for u in U}
    starts = []
    for step, chunk in enumerate(words):
        if step % 2 == 0:
            starts.append(tuple(sum(x > 0 for x in books[u]) + 9 for u in (19, 40)))
        for u, raw in zip(U, chunk, strict=True):
            for b in bytes.fromhex(raw):
                i = b % 8
                books[u].append(-PORT[u][i] if i < 3 else order[u][i - 3])
    return books, starts


def cones(books, issues=False):
    """Each value is the latest selected event of the other observer in this one's past."""
    inwards = defaultdict(list)
    outwards = defaultdict(list)
    children = defaultdict(list)
    degree = {}

    def wire(a, b):
        children[a].append(b)
        degree[b] += 1

    for u, seq in books.items():
        for i, v in enumerate(seq):
            key = (u, i)
            degree[key] = 0
            if i:
                wire((u, i - 1), key)
            if v > 0:
                inwards[v, u].append(key)
            elif v != -42:
                outwards[u, -v].append(key)
    assert inwards.keys() == outwards.keys()
    for edge, src in outwards.items():
        for a, b in zip(src, inwards[edge], strict=True):
            wire(a, b)
    queue = deque(key for key, d in degree.items() if not d)
    seen = defaultdict(lambda: [0, 0])
    reports = {19: [], 40: []}
    while queue:
        key = queue.popleft()
        u, i = key
        if u in reports and (books[u][i] < 0) == issues:
            own = int(u == 40)
            reports[u].append(seen[key][1 - own])
            seen[key][own] = len(reports[u])
        for dest in children[key]:
            for k in (0, 1):
                seen[dest][k] = max(seen[dest][k], seen[key][k])
            degree[dest] -= 1
            if degree[dest] == 0:
                queue.append(dest)
    assert not any(degree.values())
    return reports


def relation(counts, i, j):
    if i > len(counts[19]) or j > len(counts[40]):
        return None
    return int(counts[19][i - 1] >= j) - int(counts[40][j - 1] >= i)


def changes(a, b):
    # Longest alternating chain over strictly increasing receipt pairs.
    n = min(len(a[40]), len(b[40]))
    prev = [[0, 0] for _ in range(n + 1)]
    for i in range(1, min(len(a[19]), len(b[19])) + 1):
        row = [[0, 0]]
        for j in range(1, n + 1):
            best = [max(prev[j][k], row[-1][k]) for k in (0, 1)]
            sign = relation(a, i, j)
            if sign and relation(b, i, j) == -sign:
                own = int(sign > 0)
                best[own] = max(best[own], 1 + prev[j - 1][1 - own])
            row.append(best)
        prev = row
    return max(prev[-1])


def bounds(x, indices):
    from bisect import bisect_left

    # Translate each receipt at 19 into an open interval on 40.
    out = []
    for i, _ in indices:
        lo = x[19][i - 1]
        hi = bisect_left(x[40], i) + 1
        assert 1 <= lo < hi <= len(x[40])
        out.append([lo, hi])
    return out


def slope(a, b, x):
    u = bounds(a, x)
    v = bounds(b, x)
    assert u[0][0] > v[0][1] and v[1][0] > u[1][1] and u[2][0] > v[2][1]
    na = u[1][1] - u[0][0]
    da = u[2][0] - u[1][1]
    nb = v[1][0] - v[0][1]
    db = v[2][1] - v[1][0]
    assert min(na, da, nb, db) > 0
    assert da * nb > 4 * na * db
    return {"A": u, "B": v, "cross": [da * nb, na * db]}


def compare(books):
    a, x = books["A"]
    b, y = books["B"]
    aa, bb = cones(a), cones(b)
    same = all(a[u] == b[u] for u in (19, 40))
    first = [relation(aa, *pair) for pair in x]
    second = [relation(bb, *pair) for pair in y]
    fixed = same and x == y and first == [1, -1, 1] and second == [-1, 1, -1]
    return dict(
        equal_words=same,
        baseline=x == y,
        selected=x,
        order_A=first,
        order_B=second,
        clocks=slope(aa, bb, x),
        fixed=fixed,
        longest=changes(aa, bb) if same else None,
    )


def energy(samples):
    """Check the post-run issue chains including both end comparisons."""
    paths = {
        "A": {
            19: [(19, 1, 3), (40, 9, 20), (19, 9, 51), (40, 41, 83), (19, 72, 93)],
            40: [(40, 1, 20), (19, 9, 51), (40, 41, 83), (19, 72, 90)],
        },
        "B": {
            19: [(19, 1, 21), (40, 11, 53), (19, 43, 81), (40, 71, 92)],
            40: [(19, 7, 21), (40, 11, 53), (19, 43, 81), (40, 71, 93)],
        },
    }
    totals = []
    for arm, chains in paths.items():
        books, _ = samples[arm]
        clocks = cones(books, issues=True)
        for home, path in chains.items():
            assert len(clocks[home]) == 93
            counts = Counter()
            prev, last = home, 1
            for u, i, j in [*path, (home, 93, 93)]:
                if prev == u:
                    assert last <= i
                else:
                    assert clocks[u][i - 1] >= last
                assert 1 <= i <= j <= 93 and j - i != 1
                counts[u] += j - i
                prev, last = u, j
            totals.append((counts[19], counts[40]))
    assert totals == [(65, 53), (60, 61), (58, 63), (52, 64)]
    assert (119 - 65) * (119 - 61) < 53 * 60 and (118 - 58) * (118 - 64) < 63 * 52


def delivered(pr, words):
    """Pair copies by directed occurrence without dates or a flight model."""
    slots = peers(pr)
    paid = defaultdict(list)
    heard = defaultdict(list)
    for chunk in words:
        for u, raw in zip(U, chunk, strict=True):
            for byte in bytes.fromhex(raw):
                port = byte % 8
                if port < 3:
                    v = PORT[u][port]
                    if v != 42:
                        paid[u, v].append(byte // 8)
                else:
                    heard[slots[u][port - 3], u].append(byte // 8)
    return paid == heard


def check():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    data = decompress((HERE / "words.json.gz").read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    lines = json.loads(data)
    assert len(lines) == 204
    rows = {tuple(x[:4]): x[4] for x in lines}
    assert len(rows) == 204
    from runpy import run_path

    flat = run_path(str(HERE / "flat.py"))["replay"]
    cases = []
    for pr, j in product((False, True), range(17)):
        books = {}
        paths = {}
        flat_times = {}
        for arm in ("A", "B", "null"):
            case = rows[pr, j, False, arm]
            tagged = rows[pr, j, True, arm]
            plain, _ = exercise(pr, j, False, arm)
            ideal, paths[arm] = exercise(pr, j, True, arm)
            assert plain == case and ideal == tagged
            for x, y in zip(plain, ideal, strict=True):
                assert all(
                    [w % 8 for w in bytes.fromhex(s)] == list(bytes.fromhex(t))
                    for s, t in zip(y, x, strict=True)
                )
            books[arm] = read(pr, case)
            for mark, actual in ((False, case), (True, tagged)):
                check_data, dates = flat(SPEC, PORT, pr, j, mark, arm)
                assert check_data == actual
                if arm != "null":
                    flat_times[arm] = [
                        [dates[19][a - 1], dates[40][b - 1]] for a, b in books[arm][1]
                    ]
            check_marked = read(pr, tagged)
            assert books[arm] == check_marked
            limited, no_relay = exercise(pr, j, True, arm, False)
            assert all(hit["path"] is None for hit in no_relay)
            assert books[arm] == read(pr, limited)
            # Plant a corrupted incoming label in the captured book.
            receiver = U.index(40)
            false_word = bytearray.fromhex(tagged[0][receiver])
            i = next(i for i, b in enumerate(false_word) if b % 8 >= 3)
            false_word[i] ^= 8
            altered = [chunk.copy() for chunk in tagged]
            altered[0][receiver] = false_word.hex()
            assert delivered(pr, tagged) and not delivered(pr, altered)
        if j == 0:
            energy(books)
            for arm in ("A", "B"):
                for v in (0, 7):
                    slots = [
                        z
                        for w in rows[pr, j, False, arm]
                        for z in bytes.fromhex(w[v])
                        if z < 3
                    ]
                    assert len(slots) == 93 and all(
                        len(set(slots[i : i + 3])) == 3 for i in range(91)
                    )
        assert changes(cones(books["null"][0]), cones(books["null"][0])) == 0
        signals = []
        for k in range(2):
            x, y = paths["A"][k], paths["B"][k]
            a, b = x["path"], y["path"]
            if a and b:
                change_port = a[-2][0] != b[-2][0]
                change_date = a[-1][3] != b[-1][3]
            else:
                change_port = change_date = False
            signals.append(
                dict(
                    origin=(19, 40)[k],
                    both=change_port and change_date,
                    contact=change_port,
                    date=change_date,
                    complete=bool(a and b),
                    tied=bool(x["ties"] or y["ties"]),
                )
            )
        cases.append(
            dict(
                priority=pr,
                variant=j,
                flat_times=flat_times,
                **compare(books),
                signals=signals,
                marks=paths,
            )
        )
    rec = json.loads((HERE / "RECEIPT.json").read_bytes())
    assert (
        rec["registration_digest"]
        == sha256((HERE / "PREREG.json").read_bytes()).hexdigest()
    )
    assert rec["archive_uncompressed"] == DIGEST
    assert (
        rec["post_run"]["analysis_sha256"]
        == sha256(
            json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest()
    )
    baseline = [x for x in cases if not x["variant"]]
    assert all(x["fixed"] for x in baseline) == rec["closed_gates"]["default_clock"]
    assert (
        all(s["complete"] for x in baseline for s in x["signals"])
        and any(s["both"] for x in baseline for s in x["signals"])
    ) == rec["closed_gates"]["default_signal"]
    return cases


def report(cases):
    base = [r for r in cases if r["variant"] == 0]
    print(
        "Flat account: 204/204. Minimum cross ratio strictly above",
        min(r["clocks"]["cross"][0] / r["clocks"]["cross"][1] for r in cases),
    )
    print(
        "204 runs checked. Fixed order:",
        sum(r["fixed"] for r in base),
        "/ 2 default,",
        sum(r["fixed"] for r in cases if r["variant"]),
        "/ 32 perturbations",
    )
    print("Longest chains:", dict(Counter(r["longest"] for r in cases)))
    for k in ("complete", "contact", "date", "both", "tied"):
        print(
            k,
            sum(s[k] for r in base for s in r["signals"]),
            "/ 4 default,",
            sum(s[k] for r in cases if r["variant"] for s in r["signals"]),
            "/ 64 perturbations",
        )
    print(
        "Primary",
        all(r["fixed"] for r in base),
        "signal",
        all(s["complete"] for r in base for s in r["signals"])
        and any(s["both"] for r in base for s in r["signals"]),
    )


if __name__ == "__main__":
    import sys

    result = check()
    if "--json" in sys.argv:
        print(json.dumps(result, sort_keys=True, separators=(",", ":")))
    else:
        report(result)
