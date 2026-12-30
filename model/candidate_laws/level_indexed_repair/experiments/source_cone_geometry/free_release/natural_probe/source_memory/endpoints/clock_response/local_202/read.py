"""Read local directions, four receipt clocks and externally signed return flux."""

from collections import Counter, deque
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOCAL = run_path(str(HERE.parent / "instrument.py"))


def directions(rows, sites, chart):
    out = {}
    for lane, data in enumerate(rows):
        issues = Counter()
        receipts = Counter()
        for key, s in data.items():
            h = int(key)
            if h not in sites and h not in {v for u in sites for v in chart[u][0]}:
                continue
            page = bytes.fromhex(s)
            if h in sites and h % 2 == lane:
                assert len(page) == 3
                first = page[0] % 8
                assert [b % 8 for b in page] == [(first + j) % 3 for j in range(3)]
                out[h] = first
                for b in page:
                    issues[h, chart[h][0][b % 8], b // 8] += 1
            else:
                for b in page:
                    if b % 8 < 3:
                        continue
                    u = chart[h][1][b % 8 - 3]
                    if u in sites:
                        receipts[u, h, b // 8] += 1
        assert issues == receipts
    assert out.keys() == set(sites)
    return out


def flux(records, sites, chart):
    expected = {(v, h) for h in sites for v in chart[h][0] if v not in sites}
    inward, outward = Counter(), Counter()
    for v, h, into, away in records:
        expected.remove((v, h))
        for (u, dst), pair, tally in [((v, h), into, inward), ((h, v), away, outward)]:
            sent, heard = map(bytes.fromhex, pair)
            assert all(b % 8 == chart[u][0].index(dst) for b in sent)
            assert all(b % 8 == 3 + chart[dst][1].index(u) for b in heard)
            assert bytes(b // 8 for b in sent) == bytes(b // 8 for b in heard)
            tally[h] += len(sent)
    assert not expected
    return inward, outward


def models(roster, chart, columns):
    out = {}
    for lab, (scale, values) in columns.items():
        y = int(lab)
        u = dict(zip(roster, values, strict=True))
        rem = {
            h: [u.get(v, 0) - u[h] + scale * (h == y) for v in chart[h][0]]
            for h in roster
        }
        assert scale > 0 and all(sum(vals) == 0 for vals in rem.values())
        assert all(u[h] - scale * (h == y) > 0 for h in roster)
        out[y] = scale, u, rem
    return out


def reverse(model, meters, counts, before, after, arrivals):
    possibilities = None
    for y in meters:
        den, u, rem = model[y]
        adjust = sum(
            rem[h][(start + k) % 3]
            for h, start in before.items()
            for k in range((after[h] - start) % 3)
        )
        score = (
            den * counts[y] - adjust - sum(num * u[h] for h, num in arrivals.items())
        )
        allowed = set()
        if score == 0:
            allowed.add((None, 0))
        for h, v in u.items():
            n = Q(score, v - den * (h == y))
            if n.denominator == 1 and n > 0:
                allowed.add((h, int(n)))
        possibilities = allowed if possibilities is None else possibilities & allowed
    return possibilities


def check():
    book = LOCAL["load"](HERE / "books.json.gz")
    chart = {int(h): v for h, v in book["chart"].items()}
    meters = book["meters"]
    assert meters == [0, *sorted(chart[0][0])]
    assert len(set(tuple(a) for a in book["addresses"].values())) == len(chart)
    depth = {0: 0}
    queue = deque(depth)
    while queue:
        h = queue.popleft()
        for v in chart[h][0]:
            if v not in chart or v in depth:
                continue
            depth[v] = depth[h] + 1
            queue.append(v)
    assert set(depth) == set(chart)
    for r in (3, 5):
        sites = sorted(h for h, k in depth.items() if k <= r)
        mod = models(sites, chart, book["columns"][str(r)])
        for i, prep in enumerate(book["results"]):
            before = directions(prep["before"], sites, chart)
            for trial in prep["cases"]:
                after = directions(trial["after"], sites, chart)
                incoming, outgoing = flux(trial["edges"][str(r)], sites, chart)
                clocks = {
                    y: sum(b % 8 >= 3 for b in bytes.fromhex(trial["meters"][str(y)]))
                    for y in meters
                }
                one = reverse(mod, meters[:1], clocks, before, after, incoming)
                two = reverse(mod, meters[:2], clocks, before, after, incoming)
                all_four = reverse(mod, meters, clocks, before, after, incoming)
                missing = reverse(mod, meters, clocks, before, after, {})
                h, n = trial["truth"]
                true = (h, n) if h in sites and n else (None, 0)
                assert true in all_four and all_four <= two <= one
                assert sum(outgoing.values()) - sum(incoming.values()) == true[1]
                if true[1]:
                    expected = (
                        {(8, 17), (19, 51), (21, 51)} if h == 8 else {(35, 41), (9, 41)}
                    )
                    assert two == all_four == (expected if r == 3 else {true})
                    assert len(one) == (6 if r == 3 else 2)
                else:
                    assert one == two == all_four == {(None, 0)}
                assert missing == ({(None, 0)} if n == 0 else set())
                print(
                    "radius",
                    r,
                    "homes",
                    len(sites),
                    "prep",
                    i,
                    "injected",
                    trial["truth"],
                    "received/sent",
                    sum(incoming.values()),
                    sum(outgoing.values()),
                    "possibilities one/two/four",
                    len(one),
                    len(two),
                    len(all_four),
                    "no incoming flux",
                    len(missing),
                    "truth survives",
                    true in missing,
                )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
