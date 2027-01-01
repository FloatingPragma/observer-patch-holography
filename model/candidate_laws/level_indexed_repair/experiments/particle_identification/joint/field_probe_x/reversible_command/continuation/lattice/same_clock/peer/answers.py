"""W reconstructs N's first answer from the marks on its own incoming payments."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "replay.py"))
LAB = R["LAB"]
N, W, P, Z = LAB["CREW"]
SHORT = "44c928fd03153ae1a1d2efbc3e79943f56324c39409c6078c7a3d3cef283c719"
LONG = "acfd1a63fc215c22225a95987473d9c1b24397bea46020800105cfe09e36dbdf"


def signatures(marks):
    """Emit once on receiving the first mark beyond offset seven."""
    origin, pending, previous = 2, [], 2
    for mark in marks:
        assert mark >= previous
        previous = mark
        if mark <= origin:
            continue
        if mark <= origin + 7:
            pending.append(mark - origin)
            continue
        assert pending and mark <= origin + 10
        yield tuple(pending)
        pending = []
        origin += 14
    assert not pending


def tours(name, digest):
    """Restore the credit marks implied by matched tickets in the two earlier tours."""
    raw = decompress((HERE.parent / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    data = json.loads(raw)
    code = R["table"]()
    _, later, _ = R["TEST"]["local_reader"]()
    for label, lab in LAB["read"]("books.json.gz").items():
        row = data[label]
        answers = tuple(R["decode"](bytes.fromhex(row["words"][str(N)]), code))
        ledger = []
        reports = R["audit"](lab, row, data["pairs"], answers, later, ledger=ledger)
        # Only the scorer and the historical calibration use the joint ledger.
        # Neither the command labels nor the buyer counts are inputs to signatures.
        credit, buyers = 1, 0
        marks, cuts = [], []
        for i, (u, v, _, _, _, c) in enumerate(ledger):
            if v == N:
                credit = c
            if u == N and v == W:
                marks.append(credit)
            if v not in LAB["CREW"]:
                buyers += 1
                if buyers % 28 == 1:
                    cuts.append(i + 1)
        assert marks[0] == 2 and len(cuts) == len(answers) + 1
        assert cuts[-1] == len(ledger)
        yield (
            label,
            tuple(marks[1:]),
            reports,
            [ledger[i:j] for i, j in zip(cuts, cuts[1:])],
        )


@cache
def calibration():
    decoder = {}
    truncated = defaultdict(set)
    for _, marks, reports, _ in tours("records", SHORT):
        assert {(s, d, e) for s, d, e, *_ in reports} == set(
            product(R["CUTS"], "NWPZ", "NWPZ")
        )
        for key, (_, _, _, end, *_) in zip(signatures(marks), reports, strict=True):
            a, _ = R["reading"](end)
            assert decoder.setdefault(key, a) == a
            truncated[tuple(x for x in key if x < 7)].add(a)
    assert len(decoder) == 24 and len(truncated) == 22
    assert {k: v for k, v in truncated.items() if len(v) > 1} == {
        (1, 2, 3, 4, 5, 6): {0, 2},
        (2, 2, 4, 5, 5): {1, 2},
    }
    return decoder


def check(marks, truth):
    """Predict from just W's marks, then compare with N's reports."""
    decoder = calibration()
    predicted = [decoder[key] for key in signatures(marks)]
    assert predicted == [a for a, _ in truth]
    return predicted


def hands(word, inbound):
    """Read the door at each receipt by counting only this observer's issues."""
    door = 2
    out = []
    for op in word:
        if op < 3:
            assert op == door
            door = (door + 1) % 3
        else:
            assert op == inbound
            out.append(door)
    return out


def local_books(blocks):
    words = {W: bytearray(), P: bytearray()}
    for block in blocks:
        for u, v, k, i, *_ in block:
            if u in words:
                words[u].append(k)
            if v in words:
                assert u == N
                words[v].append(i)
    return words[W], words[P]


def requests(marks, w_word):
    """W selects P receipt ordinals using only its own stream and the turn order."""
    group = []
    origin = 2
    for i, (m, hand) in enumerate(zip(marks, hands(w_word, 5), strict=True)):
        if m <= origin:
            continue
        if m <= origin + 7:
            # N cycles P,Z,W after commissioning. The next P has zero-based index i+1.
            group.append((m - origin, hand, i + 1))
        else:
            assert group and m <= origin + 10
            yield tuple((x, h) for x, h, _ in group), tuple(j for _, _, j in group)
            group = []
            origin += 14
    assert not group


@cache
def questions():
    by_w = defaultdict(set)
    for _, marks, reports, blocks in tours("records", SHORT):
        ww, pw = local_books(blocks)
        ph = hands(pw, 3)
        for (key, positions), (_, _, _, end, *_) in zip(
            requests(marks, ww), reports, strict=True
        ):
            by_w[key].add((tuple(ph[k] for k in positions), R["reading"](end)))
    assert len(by_w) == 51 and sum(map(len, by_w.values())) == 84
    direct = {}
    ask = {}
    for key, cases in by_w.items():
        options = {pair for ps, pair in cases}
        if len(options) == 1:
            direct[key] = options.pop()
            continue
        assert len(options) == len(cases) == 2
        (left, a), (right, b) = sorted(cases)
        assert a[0] == b[0] and a[1] != b[1]
        i = next(k for k in range(len(key)) if left[k] != right[k])
        ask[key] = i, left[i], a, b
    assert len(direct) == 25 and len(ask) == 26
    return direct, ask


def joint(marks, w_word, p_word, *, invert=False):
    """Post-commissioning books. P contributes at most one binary answer per report."""
    direct, ask = questions()
    ph = hands(p_word, 3)
    predicted = []
    queries = 0
    for key, positions in requests(marks, w_word):
        if key in direct:
            predicted.append(direct[key])
        else:
            i, door, yes, no = ask[key]
            queries += 1
            predicted.append(yes if (ph[positions[i]] == door) != invert else no)
    return predicted, queries


def moments(predicted, axis=0):
    """Use the commissioned start and exactly the 2,304 two-command comparisons."""
    assert len(predicted) == 2305
    values = [3 * int(a == 0) - 1 for a in [R["reading"](R["BEGIN"])[axis], *predicted]]
    result = tuple(
        Fraction(sum(values[i] * values[i + k] for i in range(2304)), 4608)
        for k in range(3)
    )
    step = Fraction((7, 1)[axis], 16)
    assert result == (1, step, step * step)
    return result


def witness(block):
    """W's local word and delivered marks relative to the initial N credit."""
    credit = 0
    word = []
    for u, v, k, i, *_ in block:
        if v == N:
            credit += 1
        if v == W:
            assert u == N
            word.append((i, credit))
        if u == W:
            word.append((k, None))
    decisive = next(j for j, (_, m) in enumerate(word) if m is not None and m > 7)
    # Each W issue on door zero supplies a causal return to N.
    assert word[decisive + 1 :].count((0, None)) >= 2
    return tuple(word)


def z_door(a, b):
    """Z's hand at H=1. Its offset is two in three of the nine readings."""
    return 1 if b == (2 if a == 1 else 0) else 2


def precedes_z(block, source, receipt):
    """Match this local receipt to a later return by this observer and a later N→Z."""
    received = returned = False
    for u, v, _, _, _, c in block:
        if v == source and c == receipt:
            received = True
        if received and u == source and v == N:
            returned = True
        if returned and u == N and v == Z:
            return True
    return False


def third_reader(marks, ww, pw, both, blocks):
    # The two forecasts are fixed before scoring against any of Z's tickets.
    wrong, queries = joint(marks, ww, pw, invert=True)
    assert all(a == x for (a, b), (x, y) in zip(both, wrong, strict=True))
    assert sum(x != y for x, y in zip(both, wrong, strict=True)) == queries == 1440
    target = [z_door(*pair) for pair in both[:-1]]
    control = [z_door(*pair) for pair in wrong[:-1]]
    assert all(z_door(*R["reading"](s)) == (2 + s[3]) % 3 for s in R["CUTS"])
    actual = [next(t[1:3] for t in block if t[0] == Z) for block in blocks[1:]]
    assert Counter(target) == {1: 768, 2: 1536}
    assert actual == [[33358340 if door == 1 else N, door] for door in target]
    assert sum(x != y for x, y in zip(target, control, strict=True)) == 992
    # W's threshold receipt, and P's queried receipt whenever needed, both
    # causally precede a Z receipt within this block. Z's scored issue is later.
    _, ask = questions()
    for block, (key, positions) in zip(blocks, requests(marks, ww), strict=True):
        credit = 0
        for u, v, _, _, _, c in block:
            credit += int(v == N)
            if v == W and credit > 7:
                assert precedes_z(block, W, c)
                break
        else:
            raise AssertionError("Missing W comparison")
        if key in ask:
            # P already held credit one before the probe.
            assert precedes_z(block, P, positions[ask[key][0]] + 2)


def verify():
    output = {}
    for label, marks, reports, blocks in tours("later", LONG):
        truth = [R["reading"](t) for _, _, _, t, *_ in reports]
        predicted = check(marks, truth)
        assert len(blocks) == 2305
        ww, pw = local_books(blocks)
        both, queries = joint(marks, ww, pw)
        assert both == truth
        third_reader(marks, ww, pw, both, blocks)
        b_moments = moments([b for a, b in both], 1)
        words = [witness(block) for block in blocks]
        actual = [next(t[2] for t in block if t[0] == N) for block in blocks[1:]]
        assert actual == [(1 - a) % 3 for a in predicted[:-1]]
        # Two finite alternatives for W, including all original signed entries.
        left, right = 638, 827
        assert words[left : left + 2] == words[right : right + 2]
        for j, commands, b in ((left, ("WZ", "NP"), 2), (right, ("WP", "NZ"), 0)):
            assert reports[j][0] == R["BEGIN"]
            assert tuple(d + e for _, d, e, *_ in reports[j : j + 2]) == commands
            assert truth[j : j + 2] == [(1, b), (0, 0)]

        def paid(j):
            return Counter(tuple(t[:4]) for block in blocks[j : j + 2] for t in block)

        assert paid(left) == paid(right)
        assert reports[left + 1][3] == reports[right + 1][3]
        output[label] = (moments(predicted), len(actual), b_moments, queries)
    return output


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("A correlations, next doors, B correlations, P questions", verify())
