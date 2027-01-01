"""A source-side test with three local clocks and an exact exterior comparison."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parents[1]
SOURCE = run_path(str(HERE / "read.py"))
METER, REPLY, DETECTOR = (SOURCE[k] for k in ("M", "B", "A"))
CODES = (1, 5, 6, 2, 1, 5, 7, 7)
TOGGLES = (1, 1, 0, 0, 1, 1, 1, 1)
ORIENTATIONS = (0, 3, 5, 6)


def failures(toggle):
    """Count P disagreements on the stationary samples of F."""
    assert len(toggle) == 8 and sorted(toggle) == [0] * 2 + [1] * 6
    return sum(v == 7 and not bit for v, bit in zip(CODES, toggle, strict=True))


def overlap(q0, q1):
    """H counts steps ending at the last three P receipts through each report."""

    def steps(q):
        return {(q - j) % 8 for j in range(3)}

    return len(steps(q0) & steps(q1))


def source_records():
    # Recover each pairing without detector results or allocation labels.
    totals, reports = Counter(), Counter()
    for panel in ("books", "slow"):
        labs = SOURCE["archive"](HERE / (panel + ".json.gz"), SOURCE["DIGESTS"][panel])
        for lab in labs:
            p, h, _, s, _, f, y = lab["sites"]
            chart = {int(v): row for v, row in lab["chart"].items()}
            for key, run in lab["runs"].items():
                if panel == "books" and key[2:] not in ("home", "four"):
                    continue
                words = run["words"]
                r, _, orientations, code, _ = METER["read"](
                    bytes.fromhex(words[str(f)]), chart[f][0], y
                )
                samples = [r + 20 + 9 * j + 4 * (j == 0) for j in range(8)]
                codes = tuple(map(code, samples))
                assert codes == CODES and tuple(sorted(orientations)) == ORIENTATIONS

                slow = REPLY["stream"](bytes.fromhex(words[str(p)]), chart[p][1], s)
                start = slow.index(True)
                early = slow[start : start + 8]
                assert tuple(map(int, early)) == (1, 0, 0, 1, 0, 1, 0, 0)
                later = slow[start + 32 : start + 43]
                (a,) = (
                    j
                    for j in range(8)
                    if later == (REPLY["shifted"](early, j) * 2)[:11]
                )
                toggle = tuple(
                    int(x == y) for x, y in zip(later[:8], later[3:], strict=True)
                )
                assert toggle == REPLY["shifted"](TOGGLES, a)
                m = failures(toggle)
                totals[a] += 1
                if panel == "slow":
                    # learned verifies each mark's own outgoing and return dates.
                    (q0,) = REPLY["learned"](run, p, h, chart, 9, 16)
                    late = REPLY["learned"](run, p, h, chart, 41, 56)
                    assert len(late) == 2 and late[1] - late[0] == 8
                    for q in late:
                        assert (q0 - q) % 8 == a
                        shared = overlap(q0, q)
                        assert (shared > 0) == (m == 0)
                        reports[shared] += 1
                    assert a == (1 - 2 * int(key[-1])) % 8
                else:
                    assert a == 0
    assert totals == {0: 64, 1: 8, 7: 8, 3: 8, 5: 8} and reports == {0: 32, 2: 32}
    return totals.total(), reports.total()


def means(toggle):
    return tuple(
        F(
            sum(
                (-1) ** (bit + (s & v).bit_count())
                for v, bit in zip(CODES, toggle, strict=True)
            ),
            8,
        )
        for s in range(8)
    )


def fits(row):
    """The fixed eight Pauli effects, including both unsharp settings."""
    z, left, right, d, m, u, v, n = row
    a, b = left - right, m - n
    size = z * z + (a * a + b * b) / 3
    return size <= 1 and d == 0 and left + right == m + n == -z and u == v == z / 2


def variants():
    """Stress the rotation claim by including all placements of the two zeros."""
    for i, j in combinations(range(8), 2):
        toggle = tuple(int(k not in (i, j)) for k in range(8))
        row = means(toggle)
        m = failures(toggle)
        assert row[3] == F(m, 2)
        assert row[0] + row[1] + row[2] == row[0] + row[4] + row[7] == -row[3]
        assert fits(row) == (j < 6 and (j - i) % 2 == 1)
        yield toggle, row


def check_exterior(lab, cases):
    outside = DETECTOR["exterior"](lab)
    root, _, end, _ = DETECTOR["audit"](lab, outside)
    # Map every triple to the complete exterior transcript on a fixed setting.
    signatures = {}
    for key, books in lab["records"].items():
        v, first, flip, s = map(int, key)
        if flip:
            continue
        triple = first ^ (v & s)
        transcript = tuple(books[k] for k in outside)
        assert signatures.setdefault((s, triple), transcript) == transcript
        measured = DETECTOR["R"]["observe"](bytes.fromhex(books[str(root)]))
        assert measured == (-1) ** triple.bit_count()
        if s == 7:
            hit = DETECTOR["observe"](bytes.fromhex(books[str(end)])) == 5
            assert hit == (triple == 0)
    assert len(signatures) == 64
    for toggle, row in cases:
        tickets = SOURCE["tickets"](CODES, ORIENTATIONS, toggle)
        for sign, pool in ((1, tickets), (-1, SOURCE["opposite"](tickets))):
            for s in range(8):
                actual = Counter(
                    tuple(lab["records"][f"{v}{t}0{s}"][k] for k in outside)
                    for v, t in pool
                )
                expected = Counter()
                for triple in range(8):
                    weight = 4 * (1 + sign * (-1) ** triple.bit_count() * row[s])
                    assert weight.denominator == 1 and weight >= 0
                    expected[signatures[s, triple]] += int(weight)
                assert actual == expected
    return root, end


def check():
    histories, reports = source_records()
    rotations = []
    for a in range(8):
        toggle = REPLY["shifted"](TOGGLES, a)
        m = failures(toggle)
        row = means(toggle)
        rotations.append(m)
        dist = min(a, 8 - a)
        assert m == max(0, dist - 2) and overlap(0, -a) == max(0, 3 - dist)
        if not m:
            z, left, right, _, middle, _, _, n = row
            assert z * z + ((left - right) ** 2 + (middle - n) ** 2) / 3 == 1 - F(
                dist, 3
            )
        assert fits(row) == (m == 0) == (overlap(0, -a) > 0)
        assert all(overlap(q, q - a) == overlap(0, -a) for q in range(8))
    assert rotations == [0, 0, 0, 1, 2, 1, 0, 0]
    cases = list(variants())
    assert len(cases) == 28 and sum(fits(row) for _, row in cases) == 9
    mounts = tuple(check_exterior(lab, cases) for lab in DETECTOR["archive"]())
    assert mounts == ((1028, 1024), (32674306, 32674308), (32674306, 32674308))
    return histories, reports, tuple(rotations)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
