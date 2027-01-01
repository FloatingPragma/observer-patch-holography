"""Trace exact credits from a relay to a same-lane sponsor and back."""

from bisect import bisect_left
from collections import Counter, namedtuple
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "read.py"))
D, R, IDS = B["D"], B["R"], B["ids"]
Trial = namedtuple("Trial", "books paid known")


def reports(trial, source, dest):
    return [row[source] for row in trial.known[dest]]


def paths(trial, source, label, dest, credit):
    # Follow every payment whose sender still has the exact mark. Allow
    # waiting, repeated stations and multiple receipts of the same mark.
    paid, known = trial.paid, trial.known
    receipt, payer, issue = paid[dest][credit - 1]
    count = bisect_left(paid[payer], (issue,))
    if known[payer][count][source] != label:
        return
    edge = (payer, issue, dest, receipt)
    if payer == source:
        assert count == label
        yield (edge,)
        return
    while count and known[payer][count][source] == label:
        for route in paths(trial, source, label, payer, count):
            yield route + (edge,)
        count -= 1


def leg(trial, source, label, dest, credit, route):
    marks = reports(trial, source, dest)
    assert marks[credit - 1] < label == marks[credit]
    (chain,) = paths(trial, source, label, dest, credit)
    assert len(chain) == 4
    assert [IDS[u] for u, _, _, _ in chain] + [IDS[dest]] == list(route)
    return chain


def echoes(trial, arm, other, changed, second):
    relay, sponsor = IDS.index(arm[-1]), IDS.index(arm[0])
    out = reports(trial, relay, sponsor)
    back = reports(trial, sponsor, relay)
    # Enrol every increase at the sponsor, including unfinished questions.
    questions = [(k, j) for j, k in enumerate(out) if j and out[j - 1] < k]
    k0, j0 = questions[0]
    assert questions == [(k0 + i * 6, j0 + i * 2) for i in range(len(questions))]
    assert len(questions) in (38, 39)
    answers = []
    for i, (k, j) in enumerate(questions):
        n = bisect_left(back, j)
        if i == 38:
            assert n == len(back)
            continue
        outward = leg(trial, relay, k, sponsor, j, arm[::-1])
        path = arm if changed and not second else other
        reply = leg(trial, sponsor, j, relay, n, path)
        answers.append((k, j, n, outward, reply))
    assert len(answers) == 38
    return questions, answers


def calendars(trials, first, relay, sponsor):
    # Construct two controls. At either delay, keep every date at the
    # six unchanged stations fixed across placements. Also fix all endpoint
    # dates across delays. Each new set of pins must pass the full witness.
    shared = [u for u, b in enumerate(trials[0].books) if b == trials[1].books[u]]
    assert len(shared) == 6 and relay in shared and sponsor in shared

    def extend(d, **kw):
        return [R["witness"](t.books, t.paid, d, 1, **kw) for t in trials]

    def later(dates, sites):
        a, b = dates
        return {u: list(map(max, a[u], b[u])) for u in sites}

    starts = extend(200, lead=2500 - 3000 * (first == 19))
    ends = later(starts, (relay, sponsor))
    for d in (100, 200):
        dates = extend(d, clocks=ends)
        result = extend(d, clocks=later(dates, shared))
        assert all(row[u] == ends[u] for row in result for u in ends)
        yield d, result


def elapsed(out, back, dates):
    # Time each leg separately to leave out the sponsor's turnaround.
    f, g = B["duration"](out, dates)
    r, s = B["duration"](back, dates)
    return f + r, g + s


def compare(pr, pair, first, trials):
    if pair == (10, 3):
        arm, other = (40, 23, 10, 3, 8), (40, 23, 38, 21, 8)
        changed = not pr
    else:
        assert pair == (21, 38)
        arm, other = (19, 8, 21, 38, 23), (19, 8, 3, 10, 23)
        changed = pr
    relay, sponsor = IDS.index(arm[-1]), IDS.index(arm[0])
    (qa, a), (qb, b) = [echoes(t, arm, other, changed, s) for s, t in enumerate(trials)]
    assert qa == qb
    controls = list(calendars(trials, first, relay, sponsor))
    for (k, j, n, out, back), (k2, h, m, out2, back2) in zip(a, b, strict=True):
        assert (k, j) == (k2, h)
        assert out[0][:2] == out2[0][:2] and back[0][:2] == back2[0][:2]
        assert (n - k, m - k) == ((4 + int(pr), 6) if changed else (4, 4))
        r, s = back[-1][3], back2[-1][3]
        word = trials[0].books[relay][r : s + 1]
        assert word == (bytes([4, 5] if pr else [3, 4, 5]) if changed else bytes([3]))
        for d, (dates, dates2) in controls:
            f, g = elapsed(out, back, dates)
            f2, g2 = elapsed(out2, back2, dates2)
            assert f == f2 == 8 * d
            assert g2 - g == dates[relay][s] - dates[relay][r]
    return (arm[-1], pr, n - k, m - k), len(a), len(qa) - len(a)


def register(native, trial, row):
    # The endpoints have the same parity. On separate copies register
    # each endpoint with each payer at the other end, in both traversals.
    pr, pair, hand, first, _, source, _, words, _ = row
    relay, sponsor, far = (8, 40, 19) if pair[0] == 10 else (23, 19, 40)
    base = native["A"]["R"]["A"]["apparatus"](pr)
    for sender, receiver in ((relay, sponsor), (sponsor, relay)):
        views = {}
        for payer in D["P"]["slots"](pr)[receiver]:
            reg = (payer, sender) if payer % 2 == 0 else (sender, payer)
            a, idx = native["A"]["R"]["SWAP"](base, *reg)
            assert idx[reg[0]] == 0 and idx[reg[1]] == a.bea
            assert all(a.address(idx[u]) == base.address(u) for u in IDS)
            for rev in (False, True):
                cash = native["prepare"](a, idx, hand, pair, source, rev)
                cut, books, views2 = native["take"](
                    cash, idx, reg, first, far, relay, 0, rev
                )
                assert cut is None and books == words
                for i, u in enumerate(reg):
                    assert (
                        views2[i]
                        == reports(trial, IDS.index(reg[1 - i]), IDS.index(u))[1:]
                    )
                views[IDS.index(payer)] = [0] + views2[reg.index(payer)]
        found = [0]
        for _, v, issue in trial.paid[IDS.index(receiver)]:
            k = bisect_left(trial.paid[v], (issue,))
            found.append(max(found[-1], views[v][k]))
        assert found == reports(trial, IDS.index(sender), IDS.index(receiver))


def check(native=None):
    prices = B["prices"]()
    menu = {}
    for row in B["load"]():
        pr, pair, hand, first, pulse, source, slot, words, marks = row
        if pulse:
            continue
        assert slot is None
        boxes = menu.setdefault((pr, tuple(pair), tuple(hand), first), {})
        second = prices[pr, tuple(pair), tuple(hand), first, source]
        assert second not in boxes and pair[second] == source
        books = tuple(map(bytes.fromhex, words))
        paid = D["routes"](pr, books)
        trial = Trial(books, paid, B["replay"](paid))
        home, opp, far = (40, 38, 19) if pair[0] == 10 else (19, 3, 40)
        for u, (x, y) in zip((home, pair[0], opp), marks, strict=True):
            assert x == reports(trial, IDS.index(far), IDS.index(u))[1:]
            assert y == reports(trial, IDS.index(u), IDS.index(far))[1:]
        if native:
            register(native, trial, row)
        boxes[second] = trial
    totals = Counter()
    unfinished = 0
    assert len(menu) == 20
    for (pr, pair, _, first), t in menu.items():
        key, size, tail = compare(pr, pair, first, (t[0], t[1]))
        totals[key] += size
        unfinished += tail
    assert totals == {
        (8, False, 4, 6): 190,
        (8, True, 4, 4): 190,
        (23, False, 4, 4): 190,
        (23, True, 5, 6): 190,
    }
    assert unfinished == 12
    print("Relay, reversed priority, first and second gaps", totals)
    print("Paired questions without a return", unfinished)
    if native:
        print("Both endpoint reports reconstructed from native payer registrations.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit(
            "Enable assertions. Pass --native to repeat payer registrations."
        )
    check(run_path(str(HERE / "acquire.py")) if sys.argv[1:] else None)
