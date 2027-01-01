"""Read 131 locally. Independently reconstruct the proposed dates from signed payments."""

from collections import Counter, defaultdict
from functools import cache
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
F = A["F"]
D = F["D"]
SHA = "60c3a569cb42131d7d138eeca02718bbed384c4914c341f2aa826f6dcf989c87"


def load():
    raw = decompress(A["OUT"].read_bytes())
    assert sha256(raw).hexdigest() == SHA
    data = json.loads(raw)
    ctl = decompress((HERE / "control.json.gz").read_bytes())
    assert (
        sha256(ctl).hexdigest()
        == "9b3bcfd7ca10570789a6e64b0ad8284d8ad3ea6523e269181a7082f09aec26f7"
    )
    ctl = json.loads(ctl)
    assert len(data) == 90 and len(ctl) == 78
    D["DIGESTS"]["further"] = F["FURTHER"], 12
    first = list(D["panels"]("further"))
    for k, w, r, mark in first:
        m = data[k]["marks"]
        assert m["131"] == mark["131"]
        yield k, w, r, m
    raw = (D["N"]["R"]["LOOPS"] / "source.json.gz").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"
    )
    source = json.loads(decompress(raw))
    for k, row in data.items():
        if "/two-" in k:
            _, r = D["N"]["F"]["disclosed"](
                "plain/" + k, dict(row["panel"], words={}), source
            )
            ports = {int(u): v for u, v in r["roster"].items()}
            w = {
                int(u): D["N"]["S"]["answer"](int(u), bytes.fromhex(v), ports)
                for u, v in row["panel"]["words"].items()
            }
            yield k, w, r, {**row["marks"], **ctl[k]["marks"]}


def reached(w, stop):
    """Close one 131 prefix under matched payments. Return the length reached at 135."""
    issued = defaultdict(list)
    end = Counter()
    todo = [(131, stop)]
    while todo:
        u, i = todo.pop()
        if i <= end[u]:
            continue
        begin = end[u]
        end[u] = i
        for inc, v in w[u][begin:i]:
            if inc:
                if not issued[v, u]:
                    issued[v, u] = [j for j, x in enumerate(w[v], 1) if x == (0, u)]
        # The last included incoming payment on each link subsumes its predecessors.
        for v, n in Counter(v for inc, v in w[u][:i] if inc).items():
            p = issued[v, u][n - 1]
            if end[v] < p:
                todo.append((v, p))
    assert end[131] == stop
    return end[135]


def observe(w, marks):
    events = [i for i, x in enumerate(w[131], 1) if x == (1, 170)]
    cut = tuple(events[j - 1] for j in (10, 17, 28))
    credits = tuple(sum(inc for inc, _ in w[131][:i]) for i in cut)
    reports = {
        int(k) if k != "131" else 170: tuple(m["131"][: credits[-1]])
        for k, m in marks.items()
    }
    answer = 194 + 2 * (reports[174][-1] >= 84)
    truth = tuple(reached(w, j) for j in cut)
    return cut, credits, reports, answer, truth


def readings():
    before, after = {}, {}
    balance = run_path(str(A["RADAR"] / "balance.py"))
    for k, w, r, m in load():
        cut, credits, reports, answer, truth = observe(w, m)
        assert all(len(x) == credits[-1] for x in reports.values())
        book = tuple(w[131][: cut[-1]])
        if "/further7-" in k:
            before[int(k.split("-")[-1])] = cut, credits, reports, answer, truth, book
        else:
            order = balance["local"](w, r, m)
            assert tuple(max(order[j - 1]) for j in (10, 17, 28)) == truth
            after[k.split("two-")[1]] = (
                reports,
                answer,
                truth[-1],
                book,
                tuple(order[27]),
            )
    return before, after


def minimum(after, peer):
    """Hit each unequal-answer pair with at least one differing input position."""
    pairs = [
        (x[0][peer], y[0][peer])
        for x in after.values()
        for y in after.values()
        if x[2] < y[2]
    ]
    bits = {
        sum(1 << i for i, (x, y) in enumerate(pairs) if x[j] != y[j]): j + 1
        for j in range(98)
    }
    full = (1 << len(pairs)) - 1
    if any(all(x == y for x, y in zip(a, b, strict=True)) for a, b in pairs):
        return None

    @cache
    def hit(mask):
        if mask == 0:
            return ()
        first = mask & -mask
        choices = (tuple(sorted((bits[z], *hit(mask & ~z)))) for z in bits if z & first)
        return min(choices, key=lambda p: (len(p), tuple(-i for i in p)))

    return hit(full)


def origin():
    # A different origin for each preparation is allowed here.
    p = F["P"]
    panels = D["archive"]("compared", p["ISSUE"]["EARLIER"])
    raw = decompress((p["HERE"] / "payer.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == p["DIGEST"]
    x, y = json.loads(raw)["final"]["C/long6-71"]
    row = panels["final"]["C/long6-71"]
    assert row[2][9] == 13 and x[9] == y[12] == 76
    assert row[3][27] == 33 and (x[27], y[32]) == (194, 196)


def audit():
    origin()
    before, after = readings()
    assert len(before) == 12 and len(after) == 78
    assert all(q == y[-1] for _, _, _, q, y, _ in before.values())
    for u in (14, 27, 31):
        cut, credits, reports, _, truth, book = before[u]
        assert cut == (70, 119, 195) and credits == (36, 61, 98)
        assert book == before[31][-1]
        assert truth == (74, 123, 196 if u == 31 else 194)
        assert reports[174][-1] == (84 if u == 31 else 81)
        assert set(reports) == {96, 168, 170, 174}
        first = {
            v: next(
                (
                    i
                    for i, (a, b) in enumerate(zip(s, before[31][2][v], strict=True), 1)
                    if a != b
                ),
                None,
            )
            for v, s in reports.items()
        }
        assert first == {
            96: None,
            168: 91 if u == 14 else None,
            170: None,
            174: 98 if u != 31 else None,
        }
        print("Buyer", u, "first difference against 31", first)
    counts = Counter((r[174][-1], n, q == n) for r, q, n, _, _ in after.values())
    assert counts == {
        (84, 196, True): 45,
        (80, 194, True): 27,
        (84, 200, False): 4,
        (83, 200, False): 2,
    }
    print("Held out", counts)
    a, b = after["12-50"], after["0-50"]
    assert a[3] == b[3] and a[0][174] == b[0][174] and (a[2], b[2]) == (196, 200)
    assert Counter(x[-1] for x in after.values()) == {
        (194, 192, 196): 45,
        (194, 192, 184): 27,
        (200, 198, 196): 6,
    }
    assert all(len(x) == 98 for r, *_ in after.values() for x in r.values())
    for v, positions in [
        (170, (70, 86, 97, 98)),
        (100, (54, 77, 81, 86, 91, 98)),
        (174, None),
    ]:
        assert minimum(after, v) == positions
        print("Smallest selection at", v, positions)
    for peers in [(170,), (100,), (174,), (170, 100), (170, 174), (100, 174)]:
        groups = defaultdict(set)
        for r, _, n, _, _ in after.values():
            groups[tuple(r[v][-1] for v in peers)].add(n)
        assert any(len(g) > 1 for g in groups.values()) == (peers != (100, 174))
    print("All 234 reached lengths from three reports with matched records.")
    return before, after


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
