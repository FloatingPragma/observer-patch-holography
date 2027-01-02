"""An alternative duration for the same local stops, using a carried mark."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

SOURCE = run_path(str(Path(__file__).with_name("records.py")))
COUNT = SOURCE["COUNT"]


def marks_at_launch(opening, rev, grants, words, raw):
    """Independently recover the mark at 23. No date from the replay."""
    r = SOURCE["A"]["W"]["Replay"](opening, rev, 21, grants[0], 38, grants[1])
    peers = (10,) if len(grants) == 3 else (10, 3, 8, 19)
    for u, count in zip(peers, grants[2:], strict=True):
        r.stock[u] += count
    marks = []
    for _ in range(1 + sum(map(len, words))):
        if not any(r.stock.values()):
            break
        old = len(r.words[23])
        r.step()
        # Door zero on an issue at 23 goes to 40. An intake cannot
        # occur in the same visit, so this is also the completion mark.
        if 0 in r.words[23][old:]:
            marks.append(r.known[23][0])
    assert r.start[0] == 121
    assert not any(r.stock.values()) and r.report() == (words, raw)
    assert marks == raw[1] and marks[0] == 120
    return [max(0, v - 121) for v in marks]


def compare(trials, p, q, modulus, scale, shifts):
    # theta = 1 of RELAY_MARK. Relative to the first stop. Each
    # purchase starts in its own ray of the same cyclic detector.
    reader = {}
    for shift, (row, marks) in zip(shifts, trials, strict=True):
        dates = [p * i + q * f for i, f in enumerate(marks[:COUNT])]
        assert len(dates) == COUNT
        previous = -p
        for i, (word, answer, r) in enumerate(
            zip(row.steps[:COUNT], row.sizes[:COUNT], dates, strict=True)
        ):
            assert (40 in word) == (i % 3 == 1)
            # V_i = R_i - 4p/9. Every +40 fits between the preceding
            # receipt and this completion. Leave intermediate postings free.
            assert 9 * previous < 9 * r - 4 * p < 9 * r
            previous = r
            slot = (shift + scale * r) % modulus
            assert reader.setdefault(slot, answer) == answer
        ratio = Q(2 * (dates[4] - dates[3]), dates[9] - dates[3])
        assert ratio == Q(p, 3 * (p + q)) < Q(18, 100)
    return reader


def local(rows, p, q):
    """Use only the first received mark as reference, no controller count."""
    for row, raw in rows:
        dates = [p * i + q * (value - raw[0]) for i, value in enumerate(raw[:COUNT])]
        assert all(t - s >= p for s, t in zip(dates, dates[1:]))
        assert Q(2 * (dates[4] - dates[3]), dates[9] - dates[3]) == Q(p, 3 * (p + q))
        assert all((40 in step) == (i % 3 == 1) for i, step in enumerate(row.steps[:COUNT]))


def check():
    common = {}
    for key, opening, *cases in SOURCE["read"]():
        trials, direct = [], []
        assert opening[1][list(SOURCE["A"]["D"]).index(40)][0] == 119
        for grants, words, raw in cases:
            if grants[:2] == [5150, 5153]:
                row, _ = SOURCE["measured"](words, key[0])
                marks = marks_at_launch(opening, key[0], grants, words, raw)
                assert grants[2] == len(trials)
                trials.append((row, marks))
                direct.append((row, raw[1]))
        assert len(trials) == 3
        for p, q, modulus, scale, shifts in (
            (20, 19, 54, 3, (0, 1, 2)), (79, 77, 72, 1, (0, 1, 3))
        ):
            local(direct, p, q)
            result = compare(trials, p, q, modulus, scale, shifts)
            assert common.setdefault(modulus, result) == result
    return common


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Cyclic detectors", *check())
