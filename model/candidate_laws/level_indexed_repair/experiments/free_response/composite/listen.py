"""Verify every return walk and compare what just the two catchers can read."""

from collections import Counter, deque
from functools import cache
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE / "sources.py"))
contacts, working, Q, book = (lab[k] for k in ("contacts", "working", "Q", "book"))


@cache
def inbound(i, priority):
    return sorted(filter(working, contacts(i)), reverse=bool(priority))


def audit(group, roster, case, priority, reports, terminals):
    w, u, v, z, x, a, b, c, n, y = group
    k, ell = terminals
    first = lab["observation"](case, roster, group)
    occupied = Counter(group)
    occupied.update(case["grants"])
    hands = Counter()
    for i, words in first.items():
        for direction, partner in words:
            if direction == "out":
                hands[i] = (contacts(i).index(partner) + 1) % 3
                occupied[i] -= 1
            else:
                occupied[i] += 1
    # Some residents may never have paid. Retain the supplied first door.
    for i, j in ((w, u), (u, w), (v, a), (z, n), (x, k), (a, b),
                 (b, c), (c, u), (n, y), (y, x)):
        if i not in hands:
            hands[i] = contacts(i).index(j)
    assert max(occupied.values()) == 1
    result = [tuple(first.get(i, ()) for i in terminals)]
    start = dict(occupied), dict(hands)
    assert len(reports) == 32
    for t, report in enumerate(reports):
        entries = {int(i): deque(bytes.fromhex(s)) for i, s in report.items()}
        answer = {k: [], ell: []}
        # One grant after clearance. Only its recipient can next pay.
        i = terminals[t % 2]
        while occupied[i]:
            side = entries[i].popleft()
            assert 0 <= side < 3 and side == hands[i]
            hands[i] = (side + 1) % 3
            j = contacts(i)[side]
            if i in answer:
                answer[i].append(("out", j))
            if not working(j):
                break
            slot = entries[j].popleft() - 3
            assert 0 <= slot < 3 and inbound(j, priority)[slot] == i
            if j in answer:
                answer[j].append(("in", i))
            i = j
        else:
            occupied[i] = 1
        assert not any(entries.values())
        result.append(tuple(tuple(answer[i]) for i in terminals))
    return start, result


def thresholds(histories, mode):
    # A cutoff is a new fixed-budget experiment. Empty answers are visible
    # as such only when the corresponding boundary is supplied.
    first_pair = first_sign = None
    words = {sites: [[], []] for sites in histories}
    for t in range(33):
        groups = {}
        for sites, (sign, records) in histories.items():
            for side, entries in enumerate(records[t]):
                fragments = words[sites][side]
                own_mark = mode == "own" and (t == 1 or side == (t - 1) % 2)
                if not t or mode == "all" or own_mark:
                    fragments.append(())
                fragments[-1] += entries
            key = tuple(tuple(parts) for parts in words[sites])
            groups.setdefault(key, []).append((sites, sign))
        if first_pair is None and [("WW", 1)] in groups.values():
            first_pair = t
        if first_sign is None and all(len({s for _, s in g}) == 1 for g in groups.values()):
            first_sign = t
    return first_pair, first_sign, len(groups)


def decode(records):
    return tuple(tuple(entry for step in records for entry in step[i]) for i in (0, 1))


def review(data, answers, index, p):
    group = data["guides"][index]
    names = dict(zip(group, "WUVZXABCNY"))
    w, u, v, z, x, a, b, c, n, y = group
    k, = set(contacts(x)) - {u, y}
    ell, = set(contacts(c)) - {u, b}
    assert k not in Q and ell not in Q
    key = f"{index}/{p}"
    history, openings, reports = {}, {}, {}
    trials = zip(data["cases"][key], answers[key], strict=True)
    for case, fresh in trials:
        name = "".join(names[i] for i in case["grants"])
        state, steps = audit(group, data["rosters"][p], case, p, fresh, (k, ell))
        openings[name] = state
        reports[name] = fresh
        # Express all signs relative to the pair from W.
        sign = Q[x] * sum(Q.get(i, 0) for i in case["grants"]) % 3
        history[name] = sign, steps
    assert len(history) == 55
    # The guide remembers the difference between these two only at Z.
    one, two = openings["WZ"], openings["ZZ"]
    assert one[0] == two[0]
    assert {i for i in one[1].keys() | two[1].keys()
            if one[1].get(i, 0) != two[1].get(i, 0)} == {z}
    both = list(zip(reports["WZ"], reports["ZZ"]))
    contact = next(t for t, (a, b) in enumerate(both, 1) if str(z) in a or str(z) in b)
    assert contact == next(t for t, (a, b) in enumerate(both, 1) if a != b)
    arrival = next(t for t, (a, b) in enumerate(zip(history["WZ"][1], history["ZZ"][1])) if a != b)
    assert 0 < contact <= arrival
    announced, own, bare = [thresholds(history, mode) for mode in ("all", "own", "bare")]
    assert announced == own and own[1] <= 32
    assert bare[1] <= 32
    if not index:
        assert history["WZ"][1][6][0] == (("in", x), ("out", 32676930))
        assert history["ZZ"][1][6][0] == ()
    print(w, k, ell, announced[1], own[1], bare[1], contact, arrival)
    assert 38 <= bare[2] <= 47
    return history


def main():
    data = book(HERE / "sources.json.gz")
    answers = book(HERE / "answers.json.gz")
    assert set(answers) == set(data["cases"]) and len(answers) == 12
    for index in range(6):
        train, test = [review(data, answers, index, p) for p in (0, 1)]
        for budget in range(28, 33):
            table = {}
            totals = {}
            for sign, records in train.values():
                pair = decode(records[:budget + 1])
                table.setdefault(pair, set()).add(sign)
                summary = tuple(tuple(sorted(Counter(local).items())) for local in pair)
                totals.setdefault(summary, set()).add(sign)
            assert any(len(labels) > 1 for labels in totals.values())
            assert any(len(labels) > 1 for labels in table.values()) == (index == 3 and budget == 28)
            if budget >= 29:
                for sign, records in test.values():
                    assert table[decode(records[:budget + 1])] == {sign}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
