"""What a terminal issue identifies from the four passive books."""

from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LOC = run_path(str(HERE / "local.py"))
INS = run_path(str(HERE / "inside.py"))
B = INS["B"]
F = B["F"]
DOC = HERE / "passive.json.gz"
BEGIN = (1, 2, 1, 0)
ORDERS = ([33, 7, 7, 65, 65], [7, 7, 33, 65, 65], [7, 7, 65, 65, 33])


def plans():
    _, move, routes, states, last = B["Q"]["census"]()
    entry = B["U"]
    prefix = []
    stops = []
    used = Counter()
    for start, p in [(B["U"], [33, 7])] + [(BEGIN, o) for o in ORDERS]:
        steps = F["prefix_to"](entry, move, start)
        stops.append(len(prefix) + len(steps))
        for u in steps + p:
            used[entry, u] += 1
            entry = move[entry][u]
            prefix.append(u)
    k = max(used.values()) + 1
    base = F["cycle"](move, states, prefix, [k] * 4)
    counts, _, _ = F["analyze"](base, move, routes, last)
    assert len(counts) == 216 and set(counts.values()) == {k}
    programs = [base]
    for a, pos in enumerate(stops[1:]):
        for b in range(3):
            if a != b:
                programs.append(base[:pos] + ORDERS[b] + base[pos + 5 :])
    programs.append([7, 33] + base[2:])
    return programs, stops


def acquire():
    bank = run_path(str(HERE / "acquire.py"))["BANK"]
    books = [bank["acquire"]([*bank["F"]["WARM"], *p]) for p in plans()[0]]
    return json.dumps(books, sort_keys=True, separators=(",", ":")).encode()


def read_paths(panel, books):
    # Parse each local issue. A receipt is always followed by exactly one issue.
    # Identify an issue by (home, local issue number). A transfer also has a
    # unique (sender, recipient, ordinal on that directed edge).
    incoming, outgoing = Counter(), Counter()
    target, child, starts, local = {}, {}, [], {}
    for u, raw in zip(panel["sites"], books, strict=True):
        tape = bytes.fromhex(raw)
        k = 0
        local[u] = []
        while k < len(tape):
            tag = (u, len(local[u]) + 1)
            local[u].append(tag)
            if tape[k] >= 3:
                v = panel["incoming"][str(u)][tape[k] - 3]
                incoming[v, u] += 1
                child[v, u, incoming[v, u]] = tag
                k += 1
            else:
                starts.append(tag)
            d = tape[k]
            assert 0 <= d < 3
            v = panel["doors"][str(u)][d]
            outgoing[u, v] += 1
            if v == panel["sink"]:
                target[tag] = (d, None)
            else:
                target[tag] = (d, (u, v, outgoing[u, v]))
            k += 1
    assert incoming == Counter(
        {e: n for e, n in outgoing.items() if e[1] != panel["sink"]}
    )
    paths = {}
    for tag in starts:
        data = []
        while True:
            d, e = target.pop(tag)
            data.append((tag[0], d))
            if e is None:
                paths[tag] = tuple(data)
                break
            tag = child.pop(e)
    assert not target and not child
    return paths


def measure(panel, bank, plan):
    direct = read_paths(panel, bank["books"])
    assert len(direct) == bank["collector"]
    rows = list(B["W"]["G"]["routes"](panel, bank))
    issues = Counter()
    out = {}
    for j, (path, end, last) in enumerate(rows):
        trace = []
        for u in path:
            tag = (u, issues[u] + 1)
            trace.append((u, issues[u] % 3))
            issues[u] += 1
        assert direct.pop(tag) == tuple(trace) and trace[-1] == end
        if j >= 6:
            assert path[0] == plan[j - 6]
            out[tag] = (j - 6, tuple(trace), tuple((d + 1) % 3 for d in last))
    assert not direct
    return out


def flag(panel, s):
    return 0 not in INS["flags"](panel, s)[1:]


def classify(panel, move, routes, states, last):
    sites = panel["sites"]
    all_steps = set((s, i) for s in states for i in sites)
    paths = {a: routes[a][0] for a in all_steps}
    touched = {a: {u for u, d in v} for a, v in paths.items()}
    neighbours = defaultdict(set)
    for s, i in all_steps:
        for j in sites:
            a = move[s][i]
            if touched[s, i] & touched[a, j]:
                continue
            b = move[s][j]
            assert paths[s, i] == paths[b, i] and paths[s, j] == paths[a, j]
            assert move[a][j] == move[b][i]
            neighbours[s, i].add((b, i))
            neighbours[b, i].add((s, i))
    groups = []
    while all_steps:
        group = {all_steps.pop()}
        while True:
            more = set().union(*(neighbours[a] for a in group)) - group
            if not more:
                break
            group.update(more)
            all_steps.difference_update(more)
        assert len({paths[a] for a in group}) == 1
        groups.append(group)
    assert len(groups) == len(set(paths.values())) == 51
    assert Counter(map(len, groups)) == {1: 15, 2: 15, 3: 6, 6: 9, 12: 3, 21: 3}
    prices = LOC["R"]["certify"]()[-1]
    widths, condition = Counter(), Counter()
    for group in groups:
        answers, bits = set(), set()
        for s, i in group:
            t = move[s][i]
            e = paths[s, i][-1]
            answers.add(LOC["marked"](t, e, prices))
            bits.add(i == e[0] and flag(panel, t))
        widths[len(answers)] += 1
        condition[len(bits)] += 1
    assert widths == {1: 30, 2: 18, 6: 3} and condition == {1: 42, 2: 9}
    print(
        "216 transitions give exactly 51 classes. 30 paths fix both prices, 42 fix the contact flag."
    )


def check():
    raw = gzip.decompress(DOC.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "972e6280713524626f639c0895302a44719c30d241df168f6ac5ce5394822161"
    )
    if sys.argv[1:]:
        assert acquire() == raw
    books = json.loads(raw)
    panel, move, routes, states, last = B["Q"]["census"]()
    classify(panel, move, routes, states, last)
    plans_list, stops = plans()
    assert len(plans_list[0]) == 864 and stops == [0, 5, 11, 17]
    marks = []
    for bank, p in zip(books, plans_list, strict=True):
        assert {k for k, v in bank.items() if v != books[0][k]} == (
            {"cuts"} if marks else set()
        )
        marks.append(measure(panel, bank, p))
    base = marks[0]
    assert len(base) == 864
    hist = Counter()
    labels = Counter()
    for _, p, s in base.values():
        if p[-1] == (33, 1):
            hist[s[:2]] += 1
            labels[
                int(p[0][0] == 33 and flag(panel, s)), INS["flags"](panel, s)[0]
            ] += 1
    assert hist.total() == 144 and all(labels[1, j] == 16 for j in (7, 33, 65))
    old = gzip.decompress((HERE / "budgets.json.gz").read_bytes())
    assert sha256(old).hexdigest() == B["DIGEST"]
    v = B["surveys"](panel, json.loads(old)[1])
    triple = B["triple"](1)[::-1]
    assert [hist[s[:2]] for s in triple] == [28, 12, 8]
    assert all(flag(panel, s) and s[1] == s[2] for s in triple)
    assert [INS["flags"](panel, s)[0] for s in triple] == [33, 7, 65]
    for n in range(1, 19):
        assert len({INS["M"]["determinant"](v[s, n]) for s in triple}) == 1
    cases = iter(marks[1:-1])
    tags = []
    for i, pos in enumerate(stops[1:]):
        (tag,) = [t for t, (k, _, _) in base.items() if k == pos + 2 * i]
        tags.append(tag)
        assert base[tag] == (pos + 2 * i, ((33, 1),), triple[i])
        assert next(s for k, _, s in base.values() if k == pos - 1) == BEGIN
        for j in range(3):
            if i == j:
                continue
            other = next(cases)
            assert set(other) == set(base)
            assert all(other[t][1] == base[t][1] for t in base)
            assert {
                t: other[t] for t in base if t[0] == 33 and base[t] != other[t]
            } == {tag: (pos + 2 * j, ((33, 1),), triple[j])}
    (tag,) = [t for t, (k, _, _) in base.items() if k == 0]
    assert base[tag][1] == marks[-1][tag][1] == ((33, 0),)
    assert not flag(panel, base[tag][2]) and flag(panel, marks[-1][tag][2])
    assert tags == [(33, 8), (33, 11), (33, 14)] and tag == (33, 4)
    tape = bytes.fromhex(books[0]["books"][2])
    ticks = [i - j for j, i in enumerate(k for k, v in enumerate(tape) if v < 3)]
    assert [ticks[n - 1] for _, n in [tag, *tags]] == [1, 2, 3, 4]
    print(
        "Same four books. Counts 7, 3, 2 per 36 on the chosen 33 issues",
        tags,
        "Flag control",
        tag,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire for eight native banks.")
    check()
