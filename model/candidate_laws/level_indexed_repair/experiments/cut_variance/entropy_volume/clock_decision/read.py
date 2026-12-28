"""Identify the first common local deadline that distinguishes the source event."""

import gzip
import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
MATERIAL = HERE.parent / "material_probe"
MASKS = (2, 3, 6, 7, 10, 11, 14, 15)


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def at_clock(words, deadline, mode):
    """Record stopping exactly at a local receipt, even within one service batch."""
    count = 0
    kept = []
    for word in bytes.fromhex(words):
        door = word & 7
        received = door >= 3
        if mode == "all" or (mode == "payers") == received:
            kept.append(door)
        count += received
        if count == deadline:
            return bytes(kept)
    raise ValueError("An arm did not reach the common local deadline")


def matches(books, credit, mode):
    target = at_clock(books[11], credit, mode)
    return [m for m, words in books.items() if at_clock(words, credit, mode) == target]


def analyze(books, seed):
    limit = min(
        sum((x & 7) >= 3 for x in bytes.fromhex(words)) for words in books.values()
    )
    assert limit == (26 if seed == 1500 else 27)
    first = {}
    for mode in ("all", "payers", "issues"):
        first[mode] = next(
            (k for k in range(1, limit + 1) if matches(books, k, mode) == [11]), None
        )
    if seed == 1501:
        assert first == dict(all=None, payers=None, issues=None)
        assert matches(books, limit, "all") == [10, 11]
        assert bytes(x & 7 for x in bytes.fromhex(books[10])) == bytes(
            x & 7 for x in bytes.fromhex(books[11])
        )
        return
    assert first == dict(all=24, payers=24, issues=None)
    assert matches(books, 23, "all") == [2, 3, 10, 11]
    sequences = {m: at_clock(w, limit, "payers") for m, w in books.items()}

    def identifies(indices):
        return {
            m
            for m, w in sequences.items()
            if all(w[k - 1] == sequences[11][k - 1] for k in indices)
        } == {11}

    assert not any(identifies([i]) for i in range(1, 25))
    assert [p for p in combinations(range(1, 25), 2) if identifies(p)] == [
        (21, 24),
        (22, 24),
    ]
    assert identifies([25])
    assert [m for m, pay in sequences.items() if pay[21] == pay[23] == 5] == [11]
    assert [m for m, pay in sequences.items() if pay[24] == 3] == [11]


def main():
    for seed in (1500, 1501):
        baseline = archive(MATERIAL / f"paired-{seed}.json.gz")
        analyze({m: baseline[str(m)]["11+10"]["45"] for m in MASKS}, seed)
    tagged = archive(MATERIAL / "tagged-paired.json.gz")
    for arms in tagged.values():
        analyze({m: arms[str(m)]["words"]["45"] for m in MASKS}, 1500)
    reports = json.loads((HERE / "decisions.json").read_bytes())
    assert set(map(int, reports)) == set(MASKS)
    common = None
    for setting, arm in reports.items():
        forward = arm["direct"]
        sets = []
        for inverted, mode in [(False, "direct"), (True, "reversed")]:
            rows = arm[mode]
            triggers = rows["triggers"]
            yes = all(r[3] == 26 for r in triggers)
            assert [r[1] for r in triggers] == [1933, 1935] and yes == (
                int(setting) == 11
            )
            assert rows["answer"] == yes
            payees = set()
            for send, receipt in rows["contacts"]:
                assert send[0] > triggers[-1][0] and send[2] == "send"
                assert receipt[2:4] == ["receive", 45] and send[4:] == receipt[4:]
                assert send[5] & 24 == (8 if yes != inverted else 16)
                payees.add(send[3])
            assert payees
            sets.append(payees)
        assert sets[0] == sets[1]
        assert [s[:5] for s, _ in forward["contacts"]] == [
            s[:5] for s, _ in arm["reversed"]["contacts"]
        ]
        common = sets[0] if common is None else common & sets[0]
    assert common == {26, 66, 68}
    train = json.loads((HERE / "pulse-intervals.json").read_bytes())["1500"]["arms"][
        "11"
    ]["paidTrain"]
    check_clock_windows(train)
    print(
        "Local-prefix and held-opening controls passed. Direct payees on all 8 settings:",
        sorted(common),
    )


def check_clock_windows(train):
    """Construct exact fits attaining both lower bounds, on every recorded ticket."""
    assert len(train) == 10
    dates = [(s - train[0][1], t - train[0][2]) for _, s, t in train]
    assert [dates[i] for i in (0, 3, 7)] == [(0, 0), (9, 5), (21, 18)]
    rate = Fraction(6, 7)
    residual = [t - rate * s for s, t in dates]
    assert max(residual) - min(residual) == Fraction(19, 7)
    for width, spread in [(Fraction(19, 13), 0), (1, Fraction(6, 7))]:
        origin = min(residual) + width
        for (s, t), gap in zip(dates, residual, strict=True):
            dx = min(width, max(0, (gap - origin) / rate))
            dy = max(0, origin - gap)
            delay = t + dy - rate * (s + dx) - origin
            assert 0 <= dx <= width and 0 <= dy <= width and 0 <= delay <= spread


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    main()
