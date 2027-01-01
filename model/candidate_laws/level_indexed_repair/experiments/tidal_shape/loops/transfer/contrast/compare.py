"""Score the three prospective tests at both intake priorities."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "fourth.py"))
TEST, HAND = LAB["TEST"], LAB["HAND"]
SOURCE = HAND["LAB"]["SOURCE"]
TARGET = {
    110: (21, (147, 79, 79), 33, [80, 84]),
    33: (86, (16, 54, 52), 110, [18, 21]),
    145: (19, (108, 186, 186), 186, [11, 13]),
    186: (7, (149, 145, 145), 145, [10, 13]),
}


def panel(row, record, priority, added):
    roster = {int(u): v for u, v in row["roster"].items()}
    start = row["start"].copy()
    for u, (doors, inputs, opening) in record["extra"].items():
        assert int(u) not in roster and start.get(u, opening) == opening
        roster[int(u)] = [doors, inputs]
        start[u] = opening
    if priority:
        roster[27] = [roster[27][0], roster[27][1][::-1]]
    grants = dict.fromkeys(TEST["BUYERS"], 7)
    grants[14] += 1
    grants[46] -= 1
    for v in added:
        grants[v] += 1
    raw, loss, _ = SOURCE["continue_opening"](
        roster, row["sink"], {u: x[2:] for u, x in start.items()}, grants
    )
    assert loss == record["loss"]
    assert {str(v): word.hex() for v, word in raw.items()} == record["words"]
    words = {u: SOURCE["answer"](u, t, roster) for u, t in raw.items()}
    return words, row | {"start": start}


def interval(words, row, u, i):
    k = i-row["start"][str(u)][0]-1
    visits = [(u, n) for n, (inc, _) in enumerate(words[u]) if inc]
    if 0 <= k < len(visits)-1:
        return visits[k:k+2]
    return None, None


def signed_control(words, pred, succ, path, root, edges, gaps, basis, earlier):
    # B with two extra at 5 or three at 14. Adjust only at the sending end.
    difference = HAND["add"](gaps[145], gaps[110], -1)
    for u, sign in ((52, -1), (145, 1)):
        assert not HAND["reduce"](HAND["add"](difference, {(u, -2): 1}, -sign), basis)
    assert not HAND["reduce"](HAND["add"](gaps[145], gaps[186], -1), basis)
    delta = {
        (37, 56): 1, (79, 108): 1, (83, 56): -1, (83, 114): 1,
        (85, 58): 1, (108, 79): -1, (110, 83): -1, (186, 145): 1,
        (37, -2): -1, (52, -2): -1, (145, -2): 1,
    }

    def value(f):
        return sum(n*((10000 if k[1] >= 0 else 0)+delta.get(k, 0)) for k, n in f.items())

    if earlier:
        for k in ((37, -2), (186, 145)):
            del delta[k]
        delta.update({(145, 186): 1, (186, 149): -1})
    offset = {x: value(f) for x, f in path.items()}
    for x, y in edges:
        p = {(x[0], y[0]): 1, (x[0], -HAND["width"](words, x)): 1}
        assert root[x] == root[y] and offset[y]-offset[x] == value(p) > 0
    LAB["ordered"](pred, succ, offset, root)
    assert [value(gaps[u]) for u in (110, 145, 186)] == [20000, 20001, 20001]


def first(data, front, pred, intervals):
    local, pairs, simple = set(), set(), set()
    words, row = data
    for u, (i, pattern, v, target) in TARGET.items():
        opening = row["start"][str(u)][0]
        trace = front[str(u)]
        assert len(trace) == sum(inc for inc, _ in words[u])
        j = i-opening-1
        a, b = intervals[u]
        assert a and b
        got = trace[j:j+2]
        if got == target:
            pairs.add(u)
        if got[1] == got[0]+1:
            simple.add(u)
        if words[u][a[1]:b[1]+1] == ((1, pattern[0]), (0, pattern[1]), (1, pattern[2])):
            local.add(u)
        for t, mark in zip((a, b), got, strict=True):
            past = TEST["R"]["reached"](pred, t)
            increment = sum(words[k][r][0] for k, r in past if k == v)
            assert increment and mark == row["start"][str(v)][0]+increment
    return local, pairs, simple


def forecast(data, front, follow, control, prefixes):
    words, row = data
    pred, succ, rc, edges = TEST["register"](data)
    start = row["start"]
    assert start["110"][0] == 11 and len(front["110"]) >= 11
    earlier = follow == 2
    source, at = (215, 18) if earlier else (33, 21)
    mark = front["110"][at-12]
    n = 1+int(mark <= 11 if earlier else mark == 77)
    a, b = interval(words, row, 110, 21)
    assert a and b
    observed = {}
    for u, t, j in [(source, rc[110, at], at-12), (79, b, 10)]:
        past = TEST["R"]["reached"](pred, t)
        delta = sum(words[k][r][0] for k, r in past if k == u)
        assert delta
        observed[u] = start[str(u)][0]+delta
        if u == source:
            assert observed[u] == mark
        elif follow:
            assert observed[u] == front["via79"][j]
    reply = words[110][b[1]] == (1, 79)
    count, sent, back = 0, None, None
    if reply and words[110][a[1]+1:b[1]] == ((0, 79),):
        (sent,) = [i for u, i in succ[110, a[1]+1] if u == 79]
        (back,) = [i for u, i in pred[b] if u == 79]
        assert words[79][sent] == (1, 110) and words[79][back] == (0, 110)
        if sent < back:
            count = 1+sum(words[79][i][0] and not words[79][i-1][0]
                          for i in range(sent+1, back))
    intervals = {u: interval(words, row, u, i) for u, (i, *_) in TARGET.items()}
    x, y = intervals[33]
    together = bool(x and y and x[1]+1 == y[1])
    later = bool(y and a in TEST["R"]["reached"](pred, y))
    if earlier:
        edges = [(x, y) for x, y in edges if 215 not in (x[0], y[0])]
    path, root, basis = HAND["forest"](words, edges)
    # A strict constant-price solution rules out vacuous implications.
    offset = {x: 10000*sum(m for (_, v), m in f.items() if v >= 0) for x, f in path.items()}
    assert all(root[x] == root[y] and offset[y]-offset[x] == 10000 for x, y in edges)
    LAB["ordered"](pred, succ, offset, root)
    gaps = {}
    for u, k in ((110, 21), (33, 86), (145, 19), (186, 7)):
        p, q = rc.get((u, k)), rc.get((u, k+1))
        if p in root and root[p] == root.get(q) and HAND["width"](words, p) == HAND["width"](words, q):
            gaps[u] = HAND["add"](path[q], path[p], -1)

    def ratio(u):
        if 110 in gaps and u in gaps:
            for r in (1, 2):
                if not HAND["reduce"](HAND["add"](gaps[110], gaps[u], -r), basis):
                    return r
        return None

    if control:
        signed_control(words, pred, succ, path, root, edges, gaps, basis, earlier)
    assert reply and (earlier or later)
    # After its issue to 52, 79 has two possible local continuations.
    first_34, first_35 = interval(words, row, 79, 34)
    pattern = (
        ((1, 52), (1, 110), (0, 108), (0, 110))
        if count == 1 else
        ((1, 110), (0, 108), (1, 52), (1, 108), (0, 110))
    )
    assert count in (1, 2) and observed[79] == 34+count and back is not None
    assert sent == (first_35 if count == 1 else first_34)[1]
    assert words[79][first_34[1]-1:back+1] == ((0, 52),) + pattern
    for u in (145, 186):
        assert ratio(u) == (None if control else count)
    prefix = words[110][:a[1]+1], tuple(front["110"][:10])
    if earlier:
        assert mark in (11, 12)
        prefixes[prefix, tuple(front["via79"][:10])].append(observed[79])
        return (n == count, observed[79] == 35, n == observed[79]-34,
                ratio(145) == n, ratio(186) == n)
    prefixes[prefix].add((observed[79], together))
    if not follow:
        local, pairs, simple = first(data, front, pred, intervals)
        assert count == n and together == (n == 2)
        assert ratio(33) == (1 if n == 1 else None)
        assert (33, 86) in rc or together
        return len(local), len(pairs), len(simple), sum(ratio(u) == 1 for u in (33, 145, 186))
    return (observed[79] == 34+n, observed[79] == 35, n == count,
            together == (n == 2), ratio(145) == n, ratio(186) == n)


def trials(follow):
    name, digest = (
        ("partners", "e9500999e388a6e12593af0fcb5bca0002416309c3dd05af567262cdc311d021"),
        ("next", "5f02a567acd394f5672abe444d7ba692645950b2061051d5c6780ec2017bba12"),
        ("earlier", "6bf113fd28b9c5d8ad5731ee73b48fc66abecfa437a0499fb39b1a963587b2a4"),
    )[follow]
    raw = decompress((HERE / (name+".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    source = json.loads(decompress((HERE.parents[1] / "source.json.gz").read_bytes()))
    data = json.loads(raw)
    assert len(data) == 2
    for priority, cases in enumerate(data):
        assert len(cases) == (9, 16, 25)[follow]
        for arm, k in (("A", 2+follow), ("B", 1+follow)):
            for added in combinations_with_replacement((0, 5, 14), k):
                tag = "-".join(map(str, added))
                record = cases[tag]
                result = panel(source[SOURCE[arm]], record, priority, added)
                yield priority, arm, tag, result, record["front"]


def main():
    expected_scores = ([34, 32, 2, 21], [15, 10, 15, 13, 14, 14], [24, 14, 24, 23, 23])
    for follow, expected in enumerate(expected_scores):
        totals = [Counter(), Counter()]
        history = [defaultdict(list if follow == 2 else set) for _ in range(2)]
        examples = {}
        for priority, arm, tag, data, front in trials(follow):
            control = arm == "B" and tag == (None, "5-5", "14-14-14")[follow]
            scores = forecast(data, front, follow, control, history[priority])
            totals[priority].update(dict(enumerate(scores)))
            if follow and arm == "A":
                at = interval(*data, 110, 21)[0][1]
                prefix = data[0][110][:at+1], front["110"][:10], front["via79"][:10]
                first, last = interval(*data, 33, 86)
                examples[priority, tag] = prefix, front["via79"][10], first[1]+1 == last[1]
            if follow and not all((scores[0], *scores[2:])):
                print(priority, arm, tag, front["110"][6 if follow == 2 else 9], front["via79"][10], scores)
        assert history[0] == history[1]
        for priority in range(2):
            if follow == 2:
                p, q = (examples[priority, k] for k in ("0-0-0-0", "0-0-0-5"))
                assert p[0] == q[0] and (p[1], q[1]) == (35, 36)
            if follow == 1:
                p, q = (examples[priority, k] for k in ("0-0-5", "0-5-5"))
                assert p[0][0] == q[0][0] and p[0][1][:-1] == q[0][1][:-1]
                assert p[1] != q[1]
        for total in totals:
            assert [total[i] for i in range(len(expected))] == expected
        print(("First", "Next", "Earlier")[follow], "correct at each priority", expected)
        if follow == 2:
            assert sum(max(Counter(v).values()) for v in history[0].values()) == 24
            assert Counter(t for v in history[0].values() for t in v) == {35: 14, 36: 11}
        if follow == 1:
            books = history[0]
            assert len({word for word, _ in books}) == 1
            by_mark = {marks: outcomes for (_, marks), outcomes in books.items()}
            assert {m[-1] for m in by_mark} == {77, 78, 80}
            assert all({t for t, _ in v} == {35 if m[-1] == 80 else 36} for m, v in by_mark.items())
            assert any(by_mark[x] != by_mark[y] and x[:-1] == y[:-1] and x[-1] == 77 and y[-1] == 80
                       for x in by_mark for y in by_mark)
            assert any(len(s) == 2 for s in by_mark.values())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
