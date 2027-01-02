"""Recover each signed entry and check the repetition after 100 arrivals from 0."""

from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
X = run_path(str(HERE.parents[2] / "read.py"))
D = X["DOORS"]
V = range(38)
N = 960
T = {(0, 1): 357, (1, 6): 306, (3, 16): 336, (2, 5): 5, (0, 0): 5}
BASE = {0, 2, 4, 10}
EXTRA = {3, 5, 11}


def archive():
    raw = decompress((HERE / "records.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "a3f5649a63e2e717254cdcd5f0da3c5a1f36182529fc4e7505ff9316ecd491ff"
    )
    return json.loads(raw)


def mark_archive():
    raw = (HERE / "marks.json").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "c34b4ddd7f172b2f0b65ff9bac50fc5b3e7fa2c25ba6c1a7d42053ced3ae3034"
    )
    return json.loads(raw)


def replay(
    slots,
    hand,
    lane,
    k,
    m,
    pages,
    marks=None,
    expected=None,
    *,
    dose=3000,
    stop=N,
    complete=None,
):
    """Reconstruct every signed page and return the first complete repeated span.

    Optionally pass 38 empty lists. marks[u][i] holds the relative credits
    of 0 and 11 known just after local posting i+1. Incoming reports merge
    by maximum. Subtracting each origin and clipping at zero commutes with
    maximum, so every relative pair starts at zero, including after AB.
    Native digests constrain the ends of intakes. Intermediate values are
    reconstructed from receipt order, not sampled separately.
    """
    assert stop >= N
    known = [(0, 0) for u in V]
    if marks is not None:
        assert len(marks) == 38 and not any(marks)
    all_halves, arrivals = sha256(), sha256()
    previous_report = None
    halves = 0
    cuts = previous = reference = None
    period = T[k, m]
    funded = BASE if m else BASE | EXTRA
    q = [dose * (u in funded) for u in V] + [0]
    total = sum(q)
    h = hand.copy()
    words = [bytearray() for u in V]
    counters = dict.fromkeys(EXTRA, 0)
    first = None
    while counters[3] < stop:
        payments = set()
        for u in range(lane, 38, 2):
            if u in funded:
                assert q[u] >= 3
            for _ in range(min(3, q[u])):
                d = h[u]
                v = D[u][d]
                words[u].append(248 + d)
                if marks is not None:
                    marks[u].append(known[u])
                h[u] = (d + 1) % 3
                q[u] -= 1
                if v == 38:
                    q[38] += 1
                else:
                    payments.add((u, v))
        lane ^= 1
        for v in range(lane, 38, 2):
            for j, u in enumerate(slots[v]):
                if (u, v) not in payments:
                    continue
                words[v].append(251 + j)
                a, b = known[v]
                x, y = known[u]
                known[v] = (max(a, x) + (v == 0), max(b, y) + (v == 11))
                if marks is not None:
                    marks[v].append(known[v])
                q[v] += 1
                if u == 0:
                    counters[v] += 1
        assert len(set(counters.values())) == 1
        halves += 1
        if expected is not None:
            sample = json.dumps(known, separators=(",", ":")).encode()
            all_halves.update(sample)
            if lane == 1:
                arrivals.update(sample)
        if lane != 1:
            continue
        n = counters[3]
        if m:
            for v in EXTRA:
                add = int(n * k % m < k)
                q[v] += add
                total += add
        assert sum(q) == total

        if n == N:
            assert pages == {str(u): words[u].hex() for u in V}
        if n >= 100 and (n - 100) % period == 0:
            state = (
                tuple(h),
                tuple(q[u] for u in V if u not in funded),
                n * k % m if m else 0,
            )
            if n == 100:
                reference = state
            else:
                assert state == reference, (k, m, n)
                span = [bytes(w[i:]) for w, i in zip(words, cuts, strict=True)]
                if first is None:
                    first = span
                assert span == first
                if marks is not None:
                    # Keep the first advance relative to the preceding posting.
                    report = []
                    for v in V:
                        i = cuts[v]
                        assert i > 0
                        a, b = marks[v][i - 1]
                        report.append([(x - a, y - b) for x, y in marks[v][i:]])
                    if previous_report is not None:
                        assert report == previous_report
                    previous_report = report
                for v in EXTRA:
                    count = sum(1 if b < 251 else -1 for b in span[v])
                    assert count == (period * k // m if m else 2)
                    if not m:
                        assert previous[v] - q[v] == count
            previous = q.copy()
            cuts = list(map(len, words))
    assert first is not None
    assert total == (4 * dose + 3 * (stop * k // m) if m else 7 * dose)
    if complete is not None:
        complete.update({str(u): words[u].hex() for u in V})
    if expected is not None:
        assert expected == [halves, all_halves.hexdigest(), arrivals.hexdigest()]
    if marks is not None:
        assert list(map(len, marks)) == list(map(len, words))
    return first


def check():
    assert set(D[0]) == EXTRA
    witness = mark_archive()
    count = 0
    for (flip, cold, group), priority in zip(archive(), (False, True), strict=True):
        assert flip is priority
        slots, h0, start = X["initial"](1744, flip, cold)
        for (pair, k, m, (setup, pages)), (expect, ratio) in zip(
            group, product((False, True), T), strict=True
        ):
            assert pair is expect and (k, m) == ratio
            h, lane = h0, start
            for v, entry in zip((34, 37) if pair else (), setup, strict=True):
                h, lane, expected = X["replay"](h, slots, [v], lane)
                assert entry == expected
            assert witness[count][:4] == [flip, pair, k, m]
            replay(
                slots,
                h,
                lane,
                k,
                m,
                pages,
                marks=[[] for _ in V],
                expected=witness[count][4:],
            )
            count += 1
    assert count == len(witness) == 20
    print(
        "Verified settlement, preparation, signed pages and held marks at all 38 workers on",
        count,
        "releases.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
