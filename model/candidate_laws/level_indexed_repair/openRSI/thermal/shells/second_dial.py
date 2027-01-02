"""Rebuild 6118's second measurement and the joint clock bounds. See SECOND_DIAL.md."""

from collections import Counter
from itertools import permutations, takewhile
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "five_rings.py"))
X, Y = R["X"], R["Y"]
LAB = run_path(str(R["A"]["LAB"] / "parallel" / "read.py"))
DIGEST = "5192f6f4a0f92e4b8ab077da10d90d8c81e0947f0e8b28a458b6f7754ffae0e1"

RELAY = "4a36b088794e7fb580841db6eae4e62288fa1345047c201033f89140404c4d73"


def read():
    sink, links, hand, book, paths, jobs = run_path(
        str(HERE / "acquire_second_dial.py")
    )["experiments"]()
    panels = run_path(str(HERE / "first_response.py"))["load"](
        "second_dial.json.gz", DIGEST
    )
    start = {u: (hand[u] + sum(row[:3])) % 3 for u, row in book.items()}
    assert start[Y] == 0 and links[Y] == [X, 6369, 5877]
    assert start[6369] == 2 and links[6369] == [sink, sink, Y]
    assert len(panels) == 2
    answer = {}
    for rev, panel in enumerate(panels):
        results = Counter()
        slots = sorted(links[Y], reverse=bool(rev))

        def bit(word, cut, n):
            assert len(word) >= cut + n and all(
                248 <= x < 251 for x in word[cut : cut + n]
            )
            replies = takewhile(lambda x: x >= 251, word[cut + n :])
            return 251 + slots.index(6369) in replies

        for (h, n), (origin, words) in zip(jobs.items(), panel, strict=True):
            assert h == origin and len(words) == n + 1
            p = paths[h]
            baseline = []
            for k, i in enumerate(i for i, u in enumerate(p) if u == Y):
                if i:
                    baseline.append(251 + slots.index(p[i - 1]))
                baseline.append(248 + k % 3)
            plain = bytes.fromhex(words[0])
            assert plain == bytes(baseline)
            for j, hexword in enumerate(words[1:], 1):
                cut = 2 * j - 1 + (h == Y)
                k = j - 1 + (h == Y)
                assert (k + 1) // 3 <= 2
                assert (
                    hexword
                    == dict(LAB["replay"](links, start, h, Y, cut, j, 0, 0, rev))[Y]
                )
                paid = bytes.fromhex(hexword)
                assert paid[: cut + 1] == plain[: cut + 1]
                yes = bit(paid, cut, 2)
                no_extra = bit(plain, cut, 1)
                assert yes == (k in (0, 1)) and no_extra == (k == 1)
                assert answer.setdefault((h, j - 1), yes) == yes
                results[yes, no_extra] += 1
        assert results == {(True, False): 48, (True, True): 14, (False, False): 27}
        print("Paid, withheld", results)
    return answer


def replay_closed(links, start, p, cut, v, extra, rev, withhold=False):
    # Rebuild the paid continuation. Only the first contact with B
    # has additional funding. The other two doors there lead to collection.
    from collections import defaultdict

    B = 6369
    notes = defaultdict(list)
    sides = dict(start)

    def receive(u, src):
        slots = sorted([w for w in links[u] if w in links], reverse=rev)
        notes[u].append(251 + slots.index(src))

    def issue(u):
        d = sides[u]
        notes[u].append(248 + d)
        sides[u] = (d + 1) % 3
        return links[u][d]

    funded = False
    for u, w in zip(p[:cut], p[1 : cut + 1], strict=True):
        assert issue(u) == w
        receive(w, u)
        if u == B and not funded:
            funded = True
            for _ in range(extra):
                assert issue(u) not in links

    def tape():
        return [bytes(notes[u]).hex() for u in (Y, B, v)]

    before = tape()
    active = {Y: 1 if withhold else 2}
    step = 0
    while active:
        incoming = defaultdict(list)
        for u, n in active.items():
            assert 1 <= n <= 3
            for _ in range(n):
                w = issue(u)
                if w in links:
                    incoming[w].append(u)
        active = {}
        for u, senders in incoming.items():
            for src in sorted(senders, reverse=rev):
                receive(u, src)
            active[u] = len(senders)
        if step == 0:
            assert active[v] == 1
            active[v] += 2
            if B not in p[:cut] and not withhold:
                assert active[B] == 1
                active[B] += extra
        step += 1
        assert step < 10000
    return before, tape()


def closed(answer):
    load = run_path(str(HERE / "first_response.py"))["load"]
    C = run_path(str(HERE / "acquire_second_dial.py"))
    assert (
        C["sha256"]((HERE / "CLOSING_ISSUE_PLAN.md").read_bytes()).hexdigest()
        == C["CLOSURE"]
    )
    _, links, hand, book, paths, jobs = C["experiments"]()
    start = {u: (hand[u] + sum(row[:3])) % 3 for u, row in book.items()}
    panels = load(
        "closing_issue.json.gz",
        "9d56a2a53048ed6e26c589ad93e1f961554837806e865d68e440f0d5be6d3830",
    )
    original = load("second_dial.json.gz", DIGEST)
    changed = iter(load("relay_dial.json.gz", RELAY))
    assert len(panels) == 2
    alone = iter(
        load(
            "helper_alone.json.gz",
            "e468870265b279bc13bd9067254a04aa9d900d43b8e94f4d23995be766285260",
        )
    )
    responses = {}
    for rev, panel in enumerate(panels):
        slots = sorted(links[Y], reverse=bool(rev))
        totals = Counter()
        silent = []
        unanswered = 0
        for (h, n), (q, rows), (baseh, old) in zip(
            jobs.items(), panel, original[rev], strict=True
        ):
            assert h == q == baseh and len(rows) == n + 1 and rows[0] == old[0]
            p = paths[h]
            for j, (i, (word, v, helper)) in enumerate(
                zip(
                    (i for i, u in enumerate(p) if i and u == Y), rows[1:], strict=True
                ),
                1,
            ):
                assert v == C["helper"](links, h, j)
                k = j - 1 + (h == Y)
                cut = 2 * j - 1 + (h == Y)
                if not any(x < 251 for x in bytes.fromhex(old[j])[cut + 2 :]):
                    silent.append((h, j))
                if k == 0:
                    assert v == X
                    r, g, w, vw = next(alone)
                    assert (r, g) == (rev, h)
                    _, after = replay_closed(links, start, p, i, v, 0, rev, True)
                    assert (w, vw) == (after[0], after[2])
                    line = bytes.fromhex(w)
                    assert line[:2] == bytes.fromhex(old[0])[:2]
                    assert line[2] == 251 + slots.index(X) and line[3] < 251
                    if len(bytes.fromhex(old[0])) == 2:
                        unanswered += 1
                initial = None
                for e in range(3):
                    r, g, jj, extra, before, inputs, after = next(changed)
                    assert (r, g, jj, extra) == (rev, h, j, e)
                    assert (before, after) == replay_closed(
                        links, start, p, i, v, e, rev
                    )
                    if e == 0:
                        assert (word, helper) == (after[0], after[2])
                        initial = before[0], inputs
                    assert initial == (before[0], inputs)
                    assert before[0] == old[0][: 2 * cut]
                    assert all(len(z) == 14 and z[1] == 31 for z in inputs)
                    assert [z[0] for z in inputs] == [
                        p[x - 1] for x in range(1, i + 1) if p[x] == Y
                    ]
                    w = bytes.fromhex(after[0])
                    end = next(x for x in range(cut + 2, len(w)) if w[x] < 251)
                    senders = [slots[x - 251] for x in w[cut + 2 : end]]
                    assert v in senders
                    yes = 6369 in senders
                    assert yes == (k in (0, 1) or (e == 2 and k in (3, 4)))
                    assert yes == (answer[h, j - 1] or (e == 2 and k >= 3))
                    fit(responses, (h, j - 1, e), yes)
                    totals[e, yes] += 1
        assert unanswered == 35
        assert len(silent) == 7 and (6114, 4) in silent and (5632, 4) in silent
        assert [totals[e, True] for e in range(3)] == [62, 62, 75]
        print("Open without helper", silent, "closed counts", totals)
    assert next(changed, None) is None and next(alone, None) is None
    return responses


def smaller(tables, responses):
    # Seven ordinary releases, and just three of the paid answers.
    stops = {}
    for h in (4941, 5401, 5632, 5636, 5873, 5877, 6114):
        for i, t in enumerate(tables[Y][h]):
            fit(stops, t, i % 3)
    zeros = {abs(a - b) for a in stops for b in stops if stops[a] != stops[b]}
    assert set(range(1, 55)) - zeros == {29, 39, 53} and 58 in zeros
    assert (
        responses[6114, 0, 0]
        and not responses[6114, 3, 0]
        and not responses[5632, 3, 0]
    )
    assert not responses[5873, 3, 0] and tables[Y][5873][3] == 29
    # Any one pair of paid stops is consistent with a 39- or 53-cycle.
    full = {}
    for h, row in tables[Y].items():
        if h != Y:
            for i, t in enumerate(row):
                fit(full, t, (i % 3, responses[h, i, 0]))
    assert max(full) < 39 * 53
    for D in (39, 53):
        sector = {}
        for t, (label, _) in full.items():
            fit(sector, t % D, label)
    paths = run_path(str(HERE / "first_response.py"))["inputs"]()[4]
    for D, shift, extra in [(55, 10, (0, 1, 2)), (39, 3, (2,)), (42, None, (0,))]:
        labels = {}
        for h, row in tables[Y].items():
            payer = paths[h][paths[h].index(Y, 1) - 1]
            s = {X: 0, 5877: 6}[payer] if shift is None else (shift if h == Y else 0)
            for i, t in enumerate(row):
                fit(labels, (t + s) % D, (i % 3, *(responses[h, i, e] for e in extra)))
        print("Full detector fit", D, shift, extra)


def fit(table, slot, label):
    assert table.setdefault(slot, label) == label


def joint(tables, answer):
    # The ordinary releases all use the same reset.
    ordinary = {}
    for h, row in tables[Y].items():
        if h == Y:
            continue
        for i, t in enumerate(row):
            fit(ordinary, t, (i % 3, answer[h, i]))
    assert len(ordinary) == 24
    zeros = {
        abs(a - b) for a in ordinary for b in ordinary if ordinary[a] != ordinary[b]
    }
    assert set(range(1, 55)) <= zeros and all(k % 55 for k in zeros)
    assert tables[Y][Y] == [0, 1, 4, 29]
    assert tables[Y][5636] == [0, 1, 2, 58, 60]
    assert answer[5636, 1] and not answer[Y, 1]
    # Check compatibility after reducing *all* dates modulo 55.
    reduced = {t % 55: v for t, v in ordinary.items()}
    shifted = {
        s
        for s in range(55)
        if all(
            (j + s) % 55 not in reduced
            or reduced[(j + s) % 55] == (i % 3, answer[Y, i])
            for i, j in enumerate(tables[Y][Y])
        )
    }
    assert shifted == {4, 9, 10, 17, 30, 33, 34, 40, 43, 44, 45, 48}
    print("Possible basis shifts", sorted(shifted))
    return {t: i for t, (i, _) in ordinary.items()}


def same_instrument(tables, answer, b):
    a = {}
    for row in tables[X].values():
        for i, t in enumerate(row):
            fit(a, t, i % 3)
    for perm in permutations(range(3)):
        zeros = {i - j for i in a for j in b if a[i] != perm[b[j]]}
        assert len({k % 55 for k in zeros}) == 55
        if perm == (0, 1, 2):
            assert set(range(-42, 42)) <= zeros
    for D, start, launch, offset in ((55, 0, 4, None), (85, 42, 0, 0), (80, 57, 10, 1)):
        sectors = {}
        bit = {}
        for t, label in a.items():
            fit(sectors, t % D, label)
        if offset is None:
            sectors = {}
            offset = 0
        for h, row in tables[Y].items():
            for i, t in enumerate(row):
                slot = (t + (launch if h == Y else start)) % D
                fit(sectors, slot, (i + offset) % 3)
                fit(bit, slot, answer[h, i])
        print("Realization", D, start, launch)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    answer = read()
    tables = R["sources"]()
    b = joint(tables, answer)
    smaller(tables, closed(answer))
    same_instrument(tables, answer, b)
