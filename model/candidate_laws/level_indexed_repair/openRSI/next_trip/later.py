"""Predict the first endpoint difference following the omitted grant at 228."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path

P = run_path(str(Path(__file__).with_name("post.py")))
F, load = P["F"], P["load"]


def trip(last, near, slots, sink, expected):
    u, w, back = [], [], None
    book = defaultdict(bytearray)
    h = 226
    while h != sink:
        last[h] = (last[h] + 1) % 3
        book[h].append(last[h])
        j = near[h][last[h]]
        if j != sink:
            book[j].append(slots[j, h])
        if j == 389:
            w.append(h)
        if j == 226:
            u.append(h)
            if w and back is None:
                back = len(u)
        h = j
    signed = {str(h): row.hex() for h, row in book.items()}
    local, digest = expected
    assert P["digest"](signed) == digest
    for h, word in zip((226, 389, 228), local, strict=True):
        assert bytes.fromhex(word).translate(P["ROUTE"]) == book[h]
    return u, w, back


def check():
    sites, _, previous, answers, active = P["cases"]()
    sink = load(P["R"]["CUT"] / "books-202-1500.json.gz")["sink"]
    grants = P["boundary"](sites, sink)
    assert grants[0] == 228
    near = {h: row["near"] for h, row in sites.items()}
    assert near[228] == [269, sink, 183]
    source = load(P["R"]["FRESH"] / "books.json.gz")["1522"]["arms"]
    matches = {
        (k, m): tests[0][1] == tests[-1][1]
        for k, m, tests in load(P["OUT"])
        if len(tests) > 1
    }
    assert set(matches) == active
    history = {(k, m): tests for k, m, tests in load(P["OUT"]) if len(tests) > 1}
    out = P["OUT"].with_name("repeat.json.gz")
    assert sha256(decompress(out.read_bytes())).hexdigest() == "3ff2f2ec68f96247c0f55d15fc63a9797496b10e5d232bcc2bcc034d23df9491"
    raw = load(out)
    assert [(k, m) for k, m, *_ in raw] == sorted(active)
    held = {(k, m): (yes, no) for k, m, yes, no in raw}
    slots = {(h, j): 3+i for h, v in sites.items() for i, j in enumerate(v["priority"])}
    starts = {}
    tally = Counter()
    earliest = set()
    positive = Counter()
    for key, m in sorted(active):
        v = key, m
        if key not in starts:
            starts[key] = F["P"]["prepare"](1522, source[key]["source"])
        full = starts[key].copy()
        for h, w in previous[v].items():
            for c in bytes.fromhex(w):
                if c & 7 < 3:
                    full[int(h)] = c
        full = {h: w & 7 for h, w in full.items()}
        missing = full.copy()
        for h in grants[1:]:
            while h != sink:
                missing[h] = (missing[h] + 1) % 3
                h = near[h][missing[h]]
        assert full[228] == 1 and missing == (full | {228: 0})
        (pa, left), (pb, right) = held[v]
        assert pa[:2] == history[v][0][1] and pb[:2] == history[v][-1][1]
        assert len(left) == len(right) == 11
        runs = [(trip(full, near, slots, sink, full_job),
                 trip(missing, near, slots, sink, short_job))
                for full_job, short_job in zip(left, right, strict=True)]
        # Compare the same receipt ordinal, discarding job boundaries.
        mismatch = []
        for h in (0, 1):
            x = [payer for a, b in runs for payer in a[h]]
            y = [payer for a, b in runs for payer in b[h]]
            mismatch.append(any(u != w for u, w in zip(x, y)))
        positive[matches[v], any(mismatch)] += 1
        prior = [0, 0]
        for n, (a, b) in enumerate(runs, 1):
            if n == 1:
                assert a == b and (tuple(a[0]), tuple(a[1]), a[2]) == answers[v]
            if a != b:
                assert a[:2] != b[:2]
                tally[n, matches[v]] += 1
                if n == 2:
                    # After three jobs both arms have a positive payer at 226.
                    j = 6 if key.startswith("6/") else 7
                    x = [h for x, y in runs[:3] for h in x[0]]
                    y = [h for x, y in runs[:3] for h in y[0]]
                    assert x[:j-1] == y[:j-1] and (x[j-1], y[j-1]) == (277, 191)
                    if key.startswith("6/"):
                        x = [h for x, y in runs[:5] for h in x[1]]
                        y = [h for x, y in runs[:5] for h in y[1]]
                        assert x[:5] == y[:5] and (x[5], y[5]) == (450, 328)
                    assert matches[v]
                    earliest.add(v)
                    print(v, "prior counts", prior, "complete", a, "omitted", b)
                break
            for i in (0, 1):
                prior[i] += len(a[i])
        else:
            raise AssertionError(v)
    assert earliest == {(k, 51) for k in ("1/0", "1/3", "6/0", "6/3")}
    assert tally == {
        (2, True): 4,
        (3, True): 6,
        (4, True): 2,
        (6, True): 1,
        (6, False): 3,
        (9, True): 2,
        (10, True): 13,
        (10, False): 2,
        (11, True): 4,
        (11, False): 7,
    }
    assert positive == {(True, True): 15, (True, False): 17, (False, False): 12}
    print("First different job and equal post books", tally)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
