"""Check the probe by D's intake clock, and check all single-page controls."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
R = run_path(str(HERE.parent / "read.py"))
Q = A["Q"]
FIRST = "f37d6cf6fbd74036181fee5b96de1a822babae8a2129ced55875b543b06be91c"
NEXT = "6b3dccec3c781be2925e62fccd622d3825e61170e31048671a51f5be655bbb3b"


def load(name, digest):
    raw = decompress(A[name].read_bytes())
    assert sha256(raw).hexdigest() == digest
    return iter(json.loads(raw))


def groups(page, slots):
    # A following issue closes the last intake. Entry order within the
    # group is irrelevant, multiplicity and payment direction matter.
    runs = [
        (inc, tuple(b % 8 for b in codes))
        for inc, codes in groupby(page, lambda b: b % 8 >= 3)
    ]
    return [
        tuple(sorted(slots[s - 3] for s in members))
        for inc, members in runs[:-1]
        if inc
    ]


def signal(heard, j, payer):
    if len(heard) < j + 1:
        return "?"
    return "".join(str(group.count(payer)) for group in heard[j - 1 : j + 1])


def phases(readers, chart, books, k):
    # Verify each input sign against the primary and intervening receipts.
    signs = []
    for u, c, p, s in readers[::2]:
        ins = groups(books[u], chart[u][1])
        primary, between = ins[2 * k - 2 : 2 * k]
        bit = int(c in primary)
        assert set(primary) == {p} | ({c} if bit else set())
        assert set(between) == {s} | ({c} if bit else set())
        signs.append(bit)
    return signs


def expected(rings, signs, middle, delay):
    # D has an optional first intake followed by complete triples,
    # then a split into the single payer and its complement.
    d, w, left, right = A["roles"](rings)
    near, far = rings[0][1], rings[1][-3]
    a, b = signs
    h = 5 - {"-": 0, "f": 1, "o": 1, "b": 2}[middle] + delay - (b ^ (delay % 2))
    return (
        [(near,)] * a
        + [tuple(sorted((near, far, w)))] * h
        + [(far,), tuple(sorted((near, w)))] * 20
    )


def verify_frames(history, chart, cut, books, free=False):
    assert len(history) == 40
    for step in history:
        R["frame"](chart, step)
    if free:
        for v in chart:
            assert books[v].startswith(cut[v] + word(history, v))


def word(history, x):
    return b"".join(bytes.fromhex(step.get(str(x), "")) for step in history)


def finished_jobs(page):
    bursts = [
        (v, tuple(q % 8 for q in group))
        for v, group in groupby(page, lambda q: q % 8 >= 3)
    ]
    incoming = [i for i, (inc, _) in enumerate(bursts) if inc]
    assert len(incoming) >= 11
    counts = []
    for pos in incoming[8:10]:
        assert not bursts[pos + 1][0]
        entries = bursts[pos + 1][1]
        assert len(entries) == len(bursts[pos][1])
        counts.extend(entries)
    assert sorted(counts) == [0, 1, 2]


def measure():
    bank = Q["load"]()
    layouts = {n: Q["LAB"]["layout"](n) for n in (5, 202)}
    first = load("FILE", FIRST)
    later = load("LATER", NEXT)
    single = defaultdict(lambda: [Counter(), Counter()])
    for n, scan, key, state, marks in A["openings"]():
        _, readers, rings, chart, _ = layouts[n]
        d, w, left, right = A["roles"](rings)
        u, _, p, _ = readers[1]
        row = bank[f"{n}/{scan}"][key]
        books, _ = Q["validate_release"](chart, rings, key, row)
        parity = int(key[0] != key[-1])
        assert set(chart[d][1]) == {w, rings[0][1], rings[1][-3]}
        for v, z in zip(sorted(chart), state, strict=True):
            launch = tuple(tuple(item) for item in row[0] if v in item[:2])
            ticket = (launch, tuple(z), books[v])
            single[n, scan, key[1], v][parity][ticket] += 1
            if v == d:
                assert [act[:2] for act in launch] == (
                    [(d, w)] if key[0] == "o" else []
                )
        for k, (lengths, _) in enumerate(marks, 1):
            cut = R["T"]["CHECK"](chart, books, lengths, readers[1], k)
            # The fixed appointment could carry a label even when the whole
            # unmarked book does not. Include the position of the cut too.
            for x, z in zip(sorted(chart), state, strict=True):
                launch = tuple(tuple(item) for item in row[0] if x in item[:2])
                single[n, scan, key[1], x, k][parity][
                    (launch, tuple(z), books[x], cut[x])
                ] += 1
            signs = phases(readers, chart, books, k)
            assert signs == [
                int(letter == "o") ^ int(k % 2 == 0) for letter in key[::2]
            ]
            saved = next(first)
            assert saved[:4] == [n, scan, key, k] and len(saved[4]) == 4
            first_left = saved[4][1]
            for j, history in enumerate(saved[4]):
                verify_frames(history, chart, cut, books, j == 0)
                heard = groups(word(history, d), chart[d][1])
                if j == 3:
                    finished_jobs(word(history, d))
                yield n, scan, key, k, j, 0, heard, w, expected(rings, signs, key[1], 0)
            for delay in (1, 2):
                if k + delay > len(marks):
                    continue
                saved = next(later)
                assert saved[:5] == [n, scan, key, k, delay]
                issued, history = saved[5:]
                assert 0 < issued < 40
                assert history[:issued] == first_left[:issued]
                incoming = [
                    i
                    for i, step in enumerate(history, 1)
                    for v in bytes.fromhex(step.get(str(u), ""))
                    if v % 8 == 3 + chart[u][1].index(p)
                ]
                assert incoming[delay - 1] == issued
                verify_frames(history, chart, cut, books)
                heard = groups(word(history, d), chart[d][1])
                finished_jobs(word(history, d))
                yield (
                    n,
                    scan,
                    key,
                    k,
                    3,
                    delay,
                    heard,
                    w,
                    expected(rings, signs, key[1], delay),
                )
    assert len(single) == (2 + 6 + 4) * 2 * 4 * 52
    for a, b in single.values():
        assert a == b and a.total() == 2
    assert next(first, None) is None and next(later, None) is None


def check():
    # The ten-payment reader cross-checks signed cuts and both originals.
    prices = run_path(str(HERE.parent / "ten" / "read.py"))["check"]()
    charge = Counter()
    for key, rows in prices.items():
        if set(key[::2]) <= set("fo"):
            T, W, N = map(sum, zip(*rows))
            if key[1] in "-b":
                assert (T, W, N) == ((67, 10, 3) if key[1] == "-" else (67, 8, 1))
            charge[T, W] += 1
    assert sum(charge.values()) == 16
    first = Counter()
    pilot = Counter()
    shifts = Counter()
    delayed = Counter()
    total = Counter()
    panel = defaultdict(Counter)
    control = defaultdict(Counter)
    for n, scan, key, k, j, delay, heard, w, goal in measure():
        odd = key[0] != key[2]
        active = key[1] in "fo"
        target = "10" if odd else "01"
        original = signal(heard, 5, w)
        if not delay:
            assert original in ("01", "10", "11")
            first[j, original == target] += 1
            control[key[1], j][odd, original] += 1
            if j == 3:
                pilot[
                    n == 202 and scan == 0 and k == 1 and active, original == target
                ] += 1
                assert (original == target) == active
                total[key[1], original.count("1")] += 1
        if j != 3:
            continue
        revised = target if active else target[::-1]
        measured = signal(heard, 9, w)
        panel[n, scan, key[1], k, delay][odd, measured] += 1
        assert len(heard) >= 10 and heard[:10] == goal[:10]
        assert measured == revised
        assert len(set(heard[8] + heard[9])) == len(heard[8] + heard[9]) == 3
        if delay:
            delayed[n, delay] += 1
        else:
            hit = next((a for a, (x, y) in enumerate(zip(heard, goal), 1) if x != y), 0)
            shifts[n, hit] += 1
    assert first == {
        (0, True): 88,
        (0, False): 232,
        (1, False): 320,
        (2, True): 126,
        (2, False): 194,
        (3, True): 160,
        (3, False): 160,
    }
    assert pilot == {(True, True): 8, (False, True): 152, (False, False): 160}
    assert total == {
        ("-", 2): 20,
        ("-", 1): 60,
        ("b", 1): 80,
        ("f", 1): 80,
        ("o", 1): 80,
    }
    assert delayed == {(202, 1): 160, (202, 2): 128, (5, 1): 96, (5, 2): 64}
    for (_, _, mid, _, _), observed in panel.items():
        flip = int(mid not in "fo")
        assert observed == {(bool(flip), "01"): 2, (not flip, "10"): 2}
    assert shifts[202, 0] == 192
    assert not any(j and j < 12 for _, j in shifts)
    assert len(panel) == 192
    print("Original comparison by actuator and success", first)
    print(
        "First later discrepancy by intake (0 means no mismatch through closed groups)",
        shifts,
    )
    print("Delayed forecasts at groups 9 and 10", delayed)
    for mid in "-fob":
        assert control[mid, 1] == {(False, "11"): 40, (True, "11"): 40}
        for word in ("01", "10", "11"):
            assert control[mid, 0][False, word] == control[mid, 0][True, word]
    print("Right only, double middle", control["b", 2])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
