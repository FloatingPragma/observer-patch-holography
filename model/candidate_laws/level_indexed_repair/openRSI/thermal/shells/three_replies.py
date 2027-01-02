"""All grant patterns at 10 through 23 units. Read only the signed book at 3."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "modular_source.py"))
W, D, HAND = M["W"], M["D"], M["HAND"]
DIGEST = "c2399dc5e3bd15ab2051e764049c204f2a9d6b73e420010ec87057e3fcd79f68"
MENU = {150: (1, 1), 147: (17, 23), 144: (21, 29)}
MIDDLE = [520, 403, 95, 6, 1, 15]


def alphabet(rev):
    # Add before the 10-side visit. Deposits between two such visits
    # can be pooled because no other worker can spend this stock.
    queue = [(tuple(HAND), (0,) * 8, 0, b"")]
    seen = set()
    endings = [set() for _ in range(24)]
    while queue:
        state = queue.pop()
        if state in seen:
            continue
        seen.add(state)
        hand, stock, budget, prefix = state
        if not any(stock):
            endings[budget].add(prefix)
        for grant in range(24 - budget):
            if grant == 0 and not any(stock):
                continue
            event = ([0, 0], [[0, 0]] * 8, hand, 0, [u % 2 for u in D])
            run = W["Replay"](event, rev, 10, 0, 3, 0)
            run.stock = dict(zip(D, stock, strict=True))
            run.stock[10] += grant
            run.run(2)
            queue.append(
                (
                    tuple(run.hand.values()),
                    tuple(run.stock.values()),
                    budget + grant,
                    prefix + bytes(run.words[3]),
                )
            )
    assert len(seen) == 503
    assert list(map(len, endings)) == [1] * 20 + [2] * 3 + [6]
    return endings


def forecast():
    def z(r):
        return Q(13, 5) * Q(198 - r, 198 + r)

    a, b, c = map(z, MENU)
    assert b * (c - a) / (c * (b - a)) == Q(17, 9)
    for slope, expected in [
        (-1, Q(28, 31)),
        (Q(-145, 338), Q(111, 116)),
        (Q(-5, 13), Q(24, 25)),
        (Q(5, 13), 1),
        (Q(145, 338), Q(581, 580)),
        (1, Q(201, 197)),
    ]:
        assert (b - a) * (1 + slope * c) / ((c - b) * (1 + slope * a)) == expected
        assert 1 / expected == Q(348, 342) * (1 + slope * a) / (1 + slope * c)
    assert [M["effective"](198, r) for r in MENU] == [517, Q(4081, 8), Q(2013, 4)]


def reply(rev, opening, label, row, seen, answers):
    n, bulk, cut, words, marks = row
    amount, m = MENU[label]
    run = W["Replay"](opening, rev, 10, amount, 3, 0)
    for _ in range(100):
        run.step()
        if sum(v < 3 for v in run.words[10]) >= m:
            break
    else:
        raise AssertionError("threshold missed")
    assert not bulk and len(run.words[10]) == cut
    run.stock[10] += n - amount
    run.finish()
    assert run.report() == (words, marks)
    w = bytes(run.words[3])
    assert w in answers[n] and w == seen.setdefault((n, label), w)
    if n == 23:
        assert len(w) == 26 and sum(i >= 3 for i in w) == 13
        if w[17] < 3:
            result = 147
        else:
            assert w[22] >= 3
            result = {10: 150, 8: 144}[W["SLOTS"][rev, 3][w[22] - 3]]
        assert result == label


def block(row, rev):
    amounts, start, *laps = row
    opening = (start, [[0, 0]] * 8, HAND, 1, [u % 2 for u in D])
    assert start == [121, 122] and len(laps) == 104
    g = dict(zip(M["SITES"], amounts, strict=True))
    sequence = []
    sender = bytearray()
    ends = []
    for j, (words, marks) in enumerate(laps):
        run = W["Replay"](opening, rev, 10, 0, 3, 0)
        run.stock = {u: g.get(u, 0) for u in D}
        run.finish()
        assert run.report()[0] == words
        assert run.local() == W["F"]["clip"](marks, opening[0])
        assert j == 0 or marks == run.raw
        assert list(run.hand.values()) == list(HAND)
        sender.extend(run.words[10])
        sequence.append(bytes(run.words[3]))
        ends.append(tuple(map(len, marks)))
        end = [v + len(m) for v, m in zip(opening[0], marks, strict=True)]
        opening = (
            end,
            run.known.values(),
            run.hand.values(),
            run.lane,
            run.sides.values(),
        )
    estimate, rem = divmod(M["at"](sender, 10, 23, rev), 104)
    assert rem == 0 and ends == [(198, estimate)] * 104
    assert sum(M["at"](w, 3, 8, rev) for w in sequence) == 198 * 104
    return sequence, estimate, opening


def check():
    forecast()
    read = W["R"]["read"]
    panel = read(HERE / "three_replies.json.gz", DIGEST)
    extras = read(HERE / "rate_transfer.json.gz", M["EXTRA"])
    for rev, (key, middle, *reports), (other, *pair) in zip(
        (False, True), panel, extras, strict=True
    ):
        assert key == other == [rev, 0, 0, 0, 113, 118]
        assert (
            middle[0] == MIDDLE
            and [tuple(r[0]) for r in pair] == list(M["CONTROLS"])[-2:]
        )
        answers = alphabet(rev)
        common = {}
        inputs = set()
        for history, (label, runs) in zip(pair + [middle], reports, strict=True):
            seq, estimate, opening = block(history, rev)
            assert label == estimate
            inputs.add(tuple(seq))
            labels = [label] + [q for q in MENU if q != label]
            assert [(v[0], q) for q, v in runs] == [(23, q) for q in labels] + [
                (n, q) for n in (19, 20) for q in (150, 147)
            ]
            for q, v in runs:
                reply(rev, opening, q, v, common, answers)
        assert len(inputs) == 1 and {r[0] for r in reports} == set(MENU)
        assert common[19, 150] == common[19, 147] and common[20, 150] != common[20, 147]
        assert len({common[23, q] for q in MENU}) == 3
        print(
            "priority",
            rev,
            "503 configurations, three messages at 23, release cross ratio 17/9",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
