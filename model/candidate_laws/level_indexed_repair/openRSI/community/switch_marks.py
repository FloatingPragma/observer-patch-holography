"""Can W recover D's door? Read only the switch team's Python funding trials."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SW = run_path(str(HERE.parent / "switch/control_path/control.py"))
E = SW["E"]
BALANCE = run_path(str(HERE / "buyer.py"))["BALANCE"]
P, A, B, C, D = range(2, 7)
EXPECTED = {
    # entrances, D returns, P replies and frozen A-to-P counts for W=A,C
    "four": (330, 68, (206, 126), (194, 144)),
    "interior": (9900, 2180, (5312, 4032), (4868, 4050)),
    "nine": (990, 274, (711, 504), (684, 324)),
    "control": (846, 234, (567, 432), (540, 324)),
}


def cuts(row, schedule, logs):
    """Only a payment by P to A advances the entrance number."""
    from_p = 3 + row["inlets"][A].index(row["sites"][P])
    to_a = row["doors"][P].index(row["sites"][A])
    before = (0,) * 7
    count = holds = 0
    repeat = False
    for batch, after in schedule:
        enters = logs[A][before[A] : after[A]].count(from_p)
        assert enters == logs[P][before[P] : after[P]].count(to_a)
        if enters:
            assert batch == (P,) and enters == 1
            count += 1
            if count >= 82:
                yield count, before, holds, repeat
            repeat = False
        if batch != (P,):
            assert (
                not repeat
                and count >= 82
                and batch.count(B) == 1
                and batch.count(D) == 2
            )
            holds += 1
            repeat = True
        before = after


def score(s, pattern):
    return pattern.get(s[:-1], 0) - pattern.get(s[1:], 0)


def check(row, w, doors, base, name, witness):
    readings, schedule, logs = SW["trial"](row, w, doors, base, name)
    worker = A + w
    via_d = 3 + row["inlets"][worker].index(row["sites"][D])
    to_d = doors[w].index(3)
    home = doors[3].index(w)
    book = logs[worker]
    first_return = book.index(via_d)
    j0 = book[:first_return].count(to_d)
    assert 1 <= j0 <= 3

    pattern, _ = BALANCE[w, row["sites"][C] == 138]
    k = len(next(iter(pattern))) + 1
    ref = "".join(map(str, SW["replies"](row, bytes.fromhex(row["books"][P]))))
    ordinary = {state: ref[i - k : i] for i, state in enumerate(base, 81)}
    assert len(ordinary) == 55
    paid = "".join(map(str, SW["replies"](row, logs[P])))
    assert len(paid) == len(readings) + 81 and paid[80] == paid[-1]
    assert paid[:81] == ref[:81]
    previous = (0,) * 7
    j = r = issues = b_issues = 0
    recent = []
    n = returns = mistakes = raw = frozen = conflicts = drift = old_drift = 0
    for number, end, h, repeat in cuts(row, schedule, logs):
        assert number == 82 + n and first_return < end[worker]
        step = book[previous[worker] : end[worker]]
        j += step.count(to_d)
        r += step.count(via_d)
        issues += sum(z < 3 for z in step)
        recent.extend(z for z in step if z >= 3)
        recent = recent[-2:]
        # Only the local record, plus one B bit if W=A.
        parity = end[worker if worker == C else B] % 2
        prediction = (j - j0 - 3 * (r - 1) + 2 * parity) % 4
        # Command history and D's actual last issue are validation data only.
        b_issues += sum(z < 3 for z in logs[B][previous[B] : end[B]])
        assert 2 * b_issues - end[B] == h
        assert 2 * issues - end[worker] == (h if worker == C else 0)
        assert prediction == j - j0 - 3 * (r - 1) + 2 * h
        state = readings[n]
        assert logs[D][end[D] - 1] == state[3]
        assert prediction == (state[3] - home) % 3
        back = prediction == 0
        assert not back or via_d in recent
        mistakes += int(not back and via_d in recent)
        returns += back

        if row["sites"][D] == 51 and name in ("nine", "interior") and number == 86:
            assert (j, j0, r, end[A], repeat) == (39, 1, 15, 232, True)
            assert (h, end[B], prediction) == (
                (3, 93, 2) if name == "nine" else (2, 92, 0)
            )
            key = row["reverse"]
            answer = tuple(bytes(logs[i][: end[i]]) for i in range(A + 1))
            assert witness.setdefault(key, answer) == answer
            launch = row["doors"][P].index(row["sites"][A])
            pcut = [i for i, slot in enumerate(logs[P]) if slot == launch][number - 1]
            pbook = bytes(logs[P][:pcut])
            assert witness.setdefault(("P", key), pbook) == pbook

        # Count every reply. Ordinary histories are attached to the same
        # last-door tuple only in the deliberately frozen comparison.
        seq = paid[number - 1 - k : number - 1]
        old = ordinary[state]
        exit_hit = doors[0][state[0]] == -1
        assert (old[-1] == "1") == exit_hit
        assert (seq[-1] == "1") == (repeat or exit_hit)
        raw += seq[-1] == "1"
        frozen += exit_hit
        conflicts += repeat and not exit_hit
        drift += score(seq, pattern)
        old_drift += score(old, pattern)
        previous = end
        n += 1
    expected = EXPECTED[name]
    assert (n, returns) == expected[:2] and n == len(readings)
    assert (raw, frozen) == expected[2 + w // 2] and raw - frozen == conflicts > 0
    assert drift == pattern.get(paid[81 - k : 80], 0) - pattern.get(paid[-k:-1], 0)
    assert abs(drift) <= 1
    ordinary_ones = 24 if worker == A else 21
    assert raw == n - SW["SWEEPS"][name] * (55 - ordinary_ones)
    if name != "control":
        a = {"four": F(8, 3), "interior": F(127, 45), "nine": F(31, 9)}[name]
        c = (56 / (3 * a - 1) + 1) / 3
        g = a - 3
        response = -g if g < 0 else 21 * g / (16 + 6 * g)
        assert F(55 * raw, n) == ordinary_ones + (55 - ordinary_ones) * response
        assert F(55 * frozen, n) == 3 * (3 * (a if worker == A else c) - 1)
        u, v = a - 2, 3 * (c - 2) / 2
        small = row["sites"][C] == 138
        if worker == C:
            residual = ((6 + 2 * v) if small else (15 + 6 * v)) * (1 - u)
        else:
            residual = (6 if small else 6 * (2 + u)) * (v - 1)
        assert residual == F(55 * old_drift, n) != 0
        assert F(55 * returns, n) == 5 * a - 2
    return mistakes, drift, old_drift


def main():
    data = decompress((E["FOUR"] / "books.json.gz").read_bytes())
    assert (
        sha256(data).hexdigest()
        == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    failures = Counter()
    sample = Counter()
    witness = {}
    drift = Counter()
    for row in json.loads(data):
        if row["funds"] != 5400:
            continue
        w, doors, words, n, overlap = E["R"]["replay"](row)
        assert not overlap
        base = E["R"]["trips"](doors, words, n)[81:136]
        for name in EXPECTED:
            errors, actual, old = check(row, w, doors, base, name, witness)
            assert errors > 0
            sample[w, name] += 1
            failures[w, name] += errors
            drift[actual] += 1
            if name == "nine" and row["sites"][C] == 138:
                assert (actual, old) == ((0, -54) if w == 0 else (1, -56))
    assert sample == {(w, name): 6 for w in (0, 2) for name in EXPECTED}
    assert set(witness) == {False, True, ("P", False), ("P", True)}
    assert failures.total() == 47165 and drift == {0: 34, 1: 14}
    cuts_total = sum(n * EXPECTED[name][0] for (_, name), n in sample.items())
    print(cuts_total, "entrances. Old false positives", failures.total(), failures)
    print("Telescoping totals by run", drift)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
