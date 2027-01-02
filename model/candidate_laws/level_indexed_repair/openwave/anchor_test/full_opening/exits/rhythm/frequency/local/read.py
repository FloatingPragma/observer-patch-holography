"""Audit every signed transfer, both clocks and the paid job. No native imports."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
X, D, V = R["X"], R["D"], R["V"]
Books = run_path(str(HERE.parents[1] / "clocks/read.py"))["Books"]


def archive():
    data = decompress((HERE / "records.json.gz").read_bytes())
    assert (
        sha256(data).hexdigest()
        == "211cf7091d74efecfab3fae6ee6fd2d30bd1a8e5e3cffd6b0ddcaf48517fb1f6"
    )
    return json.loads(data)


def replay(job, data, slots, hand, lane, start, known, blind=False):
    end = 134
    if len(job) == 4:
        a, b, k, one = job
        zero = 300 if blind else one
        n = 2
        dates = {u: d for u, d in ((34, a), (37, b)) if d}
        donors = list(dates)
        end = 360 if blind else 158
    elif len(job) == 5:
        donor, n, k, one, zero = job
        donors, date = [donor], 51
    else:
        donors, date, k = job
        n, one, zero = 2, 240, 240
    if len(job) != 4:
        dates = dict.fromkeys(donors, date)
    schedule = [
        (0, 2, zero),
        *((v, date + 6 * k, 1) for v, date in dates.items()),
        (32, 54 + 6 * k, n),
    ]
    cuts, intakes, reports, pages, restored, probe = data
    h = hand.copy()
    stock = [0, one] + [0] * 36
    credit = [0] * 38
    marks = [w.copy() for w in known]
    out = [bytearray() for _ in V]
    paid = 0
    events, at32, at18 = {}, [], []
    repeat = []
    post = []
    t = 0
    stop = False
    while any(stock):
        t += 1
        incoming = [set() for _ in V]
        for u in range(lane, 38, 2):
            for _ in range(min(stock[u], 3)):
                v = D[u][h[u]]
                out[u].append(248 + h[u])
                h[u] = (h[u] + 1) % 3
                stock[u] -= 1
                paid += u == 18
                if v < 38:
                    incoming[v].add(u)
        lane ^= 1
        for v, src in enumerate(incoming):
            if not src:
                continue
            heard = []
            for j, u in enumerate(slots[v]):
                if u not in src:
                    continue
                out[v].append(251 + j)
                stock[v] += 1
                credit[v] += 1
                heard.append(marks[u])
                marks[v] = list(map(max, marks[u], marks[v]))
                if v in (0, 11):
                    z = int(v == 11)
                    marks[v][z] = known[v][z] + credit[v]
            if v == 32 and not stop:
                at32.append([len(out[v]), heard, marks[v]])
            if v == 18 and 11 in src and not stop:
                at18.append([paid, credit[11]])
                assert marks[v][1] == known[11][1] + credit[11]
        if not blind and incoming[34] and credit[34] in (39, 45):
            repeat.append(
                (
                    t,
                    lane,
                    tuple(h),
                    tuple(stock),
                    tuple(credit),
                    tuple(tuple(z) for z in marks),
                    paid,
                    len(out[32]),
                )
            )
        if (
            len(job) == 4
            and len(post) < 3
            and paid >= (218 if blind else 134) + 12 * (k + len(post))
        ):
            post.append(
                (
                    t,
                    lane,
                    tuple(h),
                    tuple(stock),
                    tuple(credit),
                    tuple(tuple(v) for v in marks),
                    paid,
                    len(out[32]),
                    len(out[11]),
                    len(at18),
                )
            )
        for u, target, bid in schedule:
            if str(u) not in events and credit[u] >= target:
                events[str(u)] = [credit[u], [start[v] + len(out[v]) for v in V]]
                stock[u] += bid
        if (
            not stop
            and len(events) == len(schedule)
            and paid >= end + 12 * k
            and len(out[32]) >= 122 + 12 * k
        ):
            stop = True
            if not blind:
                span = t - repeat[1][0] - 14 * k
            assert stock[0] >= 21 and stock[1] >= 21
    assert stop and events == cuts and at32 == intakes and at18 == reports
    assert {str(v): w.hex() for v, w in enumerate(out) if w} == pages
    if not blind:
        early, late = repeat
        assert late[0] - early[0] == 14 and early[1:3] == late[1:3]
        assert early[3][2:] == late[3][2:]
        assert [a - b for a, b in zip(early[3][:2], late[3][:2])] == [6, 6]
        assert [late[4][v] - early[4][v] for v in (0, 11, 34, 37, 32)] == [
            15,
            15,
            6,
            6,
            6,
        ]
        assert all(y - x == 15 for u, v in zip(early[5], late[5]) for x, y in zip(u, v))
        assert late[6] - early[6] == late[7] - early[7] == 12
    if len(job) == 4:
        # Return of the pattern after the local test. Only reserves fall.
        assert len(post) == 3
        x, z = post[1:]
        assert z[0] - x[0] == 14 and x[1:3] == z[1:3], (
            job,
            x[0],
            z[0],
            x[6:],
            z[6:],
        )
        assert x[3][2:] == z[3][2:] and [x[3][v] - z[3][v] for v in (0, 1)] == [
            6,
            6,
        ]
        assert [z[4][v] - x[4][v] for v in (0, 11)] == [15, 15]
        assert all(b - a == 15 for a0, b0 in zip(x[5], z[5]) for a, b in zip(a0, b0)), (
            job
        )
        assert [b - a for a, b in zip(x[6:], z[6:])] == [12, 12, 30, 5]
        assert all(
            b - a == 12 and d - c == 15
            for (a, c), (b, d) in zip(at18[-12:-5], at18[-7:], strict=True)
        )
    # A full return of the twelve outer grants and a separate later probe.
    tail = list(range(32, 38)) * 2
    for _ in range(n):
        tail.remove(32)
    final, lane, book = X["replay"](h, slots, tail, lane)
    prepared = hand
    for u in donors:
        prepared = X["replay"](prepared, slots, [u])[0]
    assert restored == book and final == prepared and R["price"](final) == len(donors)
    assert probe == X["replay"](prepared, slots, [26], lane)[2]
    if not blind:
        return span, late[0]


def phase_reading(reports, y, start):
    return [
        t - y
        for (_, x), (_, z), (t, w) in zip(reports, reports[1:], reports[2:])
        if start + y <= t < start + 24 + y and (w - z == 5 or (z - x, w - z) == (4, 3))
    ]


def added(both):
    if both:
        file = "both.json.gz"
        digest = "8a03bac398158f663e90f6dcfdf808706156aac140afe665e6fba9ee631bb154"
    else:
        file = "control.json.gz"
        digest = "833a1be337b579ef540795202d15544d5029d3fb3efc81af2fb0d07908ae9ad7"
    raw = decompress((HERE / file).read_bytes())
    assert sha256(raw).hexdigest() == digest
    counts = Counter()
    for (flag, cold, known, panel), base in zip(
        json.loads(raw), archive(), strict=True
    ):
        assert [flag, cold, known] == base[:3]
        s, h, lane = X["initial"](1744, flag, cold)
        start = [len(bytes.fromhex(cold[str(v)])) for v in V]
        if both:
            dates = (0, 51, 52, 53, 54, 55)
            jobs = (list(job) for job in product(dates, dates, (2, 11), (246, 402)))
        else:
            jobs = (
                [donors, d, k]
                for k in (0, 3, 18)
                for donors in ([], [34], [37], [34, 37])
                for d in (range(51, 56) if donors else [51])
            )
        for (job, data), expected in zip(panel, jobs, strict=True):
            assert job == expected
            replay(job, data, s, h, lane, start, known)
            cuts, intakes, reports, pages, _, probe = data
            if both:
                da, db, k, _ = job
            else:
                donors, d, k = job
                da = d if 34 in donors else 0
                db = d if 37 in donors else 0
            y = 12 * k
            assert (
                cuts["32"][0] == 54 + 6 * k and cuts["32"][1][32] - start[32] == 107 + y
            )
            for v, d in ((34, da), (37, db)):
                if d:
                    assert (
                        cuts[str(v)][0]
                        == 6 * k
                        + ((51, 52, 54, 54, 56) if v == 34 else (51, 53, 53, 54, 55))[
                            d - 51
                        ]
                    )
            page = bytes.fromhex(pages["32"])

            def order(t):
                pair = [z >= 251 for z in page[t + y - 1 : t + y + 1]]
                assert len(pair) == 2 and sum(pair) == 1
                return int(pair[0])

            def held(t):
                pos = t + y
                # Read only completed intakes, never the first part of a pair.
                assert not any(end - len(src) < pos < end for end, src, _ in intakes)
                return max(z[1] for j, _, z in intakes if j <= pos)

            first = order(112)
            second = order(128)
            a = held(123) - held(107) - 15
            b = held(129) - held(107) - 22
            assert a == bool(da) and b == bool(db)
            assert first == (a and da <= 52) and second == (b and not first)
            pulses = phase_reading(reports, y, 110)
            assert pulses == sorted([115, 127] * a + [121, 133] * b)
            counts[a, b, first, second] += 1
            # This later probe takes no extra bids. The replay above checks
            # the minimum separately by trying all bids up through two.
            pair = [
                sum(z >= 251 for z in bytes.fromhex(probe.get(str(v), "")))
                for v in (13, 16)
            ]
            assert (
                pair
                == {(0, 0): [0, 0], (1, 0): [2, 0], (0, 1): [0, 0], (1, 1): [3, 3]}[
                    a, b
                ]
            )
            if not both:
                continue
            book = Books(s, pages)
            for t, n in ((123, 125), (129, 134 - 3 * b + 2 * first * b)):
                arrive = book.front(32, t + y, True)[18]
                assert arrive <= len(book.rows[18])
                assert sum(v <= arrive for v in book.ticks[18]) == n + y
            # The prediction is complete after 129. Even starting one later
            # there is a paid path to every pulse in the forecast window.
            after = book.front(32, 130 + y, True)[18]
            future = phase_reading(reports, y, 134)
            assert future == sorted([139, 151] * a + [145, 157] * b)
            assert reports[-1][0] >= 157 + y
            for j, (t, _) in enumerate(reports):
                if t - y in future:
                    assert after < book.got[18][11][j]
    print(file, sum(counts.values()), "verified", counts)


def check():
    count = Counter()
    lengths = set()
    for flip, (flag, cold, known, panel) in zip((False, True), archive(), strict=True):
        assert flag == flip
        s, h0, lane0 = X["initial"](1744, flip, cold)
        start = [len(bytes.fromhex(cold[str(v)])) for v in V]
        for z, v in enumerate((0, 11)):
            assert known[v][z] == sum(x % 8 >= 3 for x in bytes.fromhex(cold[str(v)]))
        for block in ([0, 1] * 6, [0] * 162, [1] * 162, [*range(32, 38)] * 2):
            assert X["replay"](h0, s, block)[0] == h0
        same = {}
        common, post, flow = {}, {}, {}
        jobs = product(
            (34, 37), range(3), (0, 1, 7, 18), ((240, 240), (402, 240), (240, 402))
        )
        for (job, data), (u, n, k, (a, b)) in zip(panel, jobs, strict=True):
            assert job == [u, n, k, a, b]
            lengths.add(replay(job, data, s, h0, lane0, start, known))
            cuts, intakes, reports, pages, restored, _ = data
            y = 12 * k
            raw = bytes.fromhex(pages["32"])
            assert (
                cuts["32"][0] == 54 + 6 * k and cuts["32"][1][32] - start[32] == 107 + y
            )
            assert cuts[str(u)][0] == 51 + 6 * k
            prefix = [z for z in intakes if z[0] <= 107 + y]
            assert prefix[-1][0] == 107 + y and prefix[-1][2] == [
                234 + 15 * k,
                231 + 15 * k,
            ]
            assert common.setdefault(k, (prefix, raw[: 107 + y])) == (
                prefix,
                raw[: 107 + y],
            )
            pulses = phase_reading(reports, y, 110)
            assert pulses == ([115, 127] if u == 34 else [121, 133])
            word = "".join("+" if x >= 251 else "-" for x in raw[107 + y : 113 + y])
            assert word[4:] == ("+-" if n == 1 or (n == 2 and u == 34) else "-+")
            if n == 0:
                # Intake maxima agree, even though one of the two reports differs.
                assert word == "-++--+"
                (a110,) = [z for z in intakes if z[0] == 110 + y]
                highest = [240 + 15 * k, 236 + 15 * k]
                assert a110[2] == highest
                assert len(set(map(tuple, a110[1]))) == (2 if u == 34 else 1)
            if n == 1:
                assert word == "--+-+-"
                common_page = (raw[: 113 + y], [z for z in intakes if z[0] <= 111 + y])
                assert same.setdefault(k, common_page) == common_page
                assert [s[32][raw[t + y - 1] - 251] for t in (110, 112)] == [21, 25]
                first = [237 + 15 * k, 234 + 15 * k]
                second = first if u == 34 else [240 + 15 * k, 236 + 15 * k]
                assert [z for z in intakes if 107 + y < z[0] <= 113 + y] == [
                    [110 + y, [first], first],
                    [112 + y, [second], second],
                ]
            if n == 2:
                assert word == ("---++-" if u == 34 else "---+-+")
                assert post.setdefault(k, Counter(raw[: 113 + y])) == Counter(
                    raw[: 113 + y]
                )
                book = Books(s, pages)
                t = cuts[str(u)][1][u] - start[u]
                assert book.front(u, t + 1, True)[32] == (105 if u == 34 else 103) + y
                first = book.front(32, 112 + y, True)[18]
                tick = sum(i <= first for i in book.ticks[18])
                assert tick == (113 if u == 34 else 118) + y
                assert (
                    first
                    < book.got[18][11][
                        next(i for i, q in enumerate(reports) if q[0] == pulses[0] + y)
                    ]
                )
                assert sorted(
                    x
                    for v in (21, 25)
                    for x in book.got[32][v]
                    if 111 + y <= x <= 113 + y
                ) == [111 + y, (112 if u == 34 else 113) + y]
            hist = [
                Counter(bytes.fromhex(pages[str(v)] + restored.get(str(v), "")))
                for v in V
            ]
            assert flow.setdefault((u, a, b), hist) == hist
            count[u, n, word] += 1
    print("Verified", count, "prefix and test lengths", lengths)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    added(False)
    added(True)
