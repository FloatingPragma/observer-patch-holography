"""Score W's independent decoder against two registered optical tours."""

from collections import Counter, defaultdict
from itertools import accumulate
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ, E, Q = (
    run_path(str(HERE / name)) for name in ("read.py", "expanded.py", "probe.py")
)
N, W, Z = READ["N"], READ["W"], READ["Z"]
T, A = READ["T"], READ["A"]
DIGEST = "50f2fce2d9faea0325657550ddd62cded7b238aedbd18196c6f88bc178cedd31"


def forecasts(marks, decisions):
    """W announces a Z lifetime receipt number and the fifth issue after it."""
    for j, (pair, index) in enumerate(decisions):
        offset = marks[index - 1] - (16 + 19 * j)
        _, three, _ = Q["read"](Q["R"]["BY_READING"][pair], Q["PROBE"])
        assert len(set(three)) == 3
        remaining = 2 - three.index(offset)
        # N's next door is W exactly at A=2. In that case the P,Z,W
        # cycle has already paid Z once more than W since commissioning.
        z_credit = 1 + index + remaining + int(pair[0] == 2)
        yield z_credit, A["z_door"](*pair)


def score_z(announced, word):
    """Use only Z's own book from lifetime credit one."""
    position = {}
    issues = []
    for symbol in word:
        if symbol < 3:
            issues.append(symbol)
        else:
            position[2 + len(position)] = len(issues)
    for tick, door in announced[:-1]:
        assert issues[position[tick] + 4] == door
    # No fifth issue in the final unfinished forecast.
    assert len(issues) - position[announced[-1][0]] == 1
    return position


def paths(decisions, windows, announced):
    """Count later issues by Z before W's decisive receipt can have reached it."""
    counts = Counter()
    actual = Counter()
    for j, ((a, b), index) in enumerate(decisions[:-1]):
        tick, predicted = announced[j]
        probe = windows[j][1]
        assert tick == max(t[-1] for t in probe if t[1] == Z)
        following = windows[j + 1][0]
        arrived = back = linked = False
        n = 0
        waiting = 0
        for pos, (u, v, door, slot, d, c) in enumerate(probe + following):
            if v == W and c == index + 2:
                arrived = True
            if arrived and u == W and v == N:
                back = True
            if back and u == N and v == Z:
                linked = True
            if pos >= len(probe) and u == Z and not linked:
                waiting += 1
        assert arrived and back and linked
        assert waiting < 4
        counts[waiting] += 1
        for u, v, k, slot, d, c in following:
            if u == Z:
                n += 1
                if n in (1, 4):
                    assert k == predicted
                    assert v == (33358340 if k == 1 else N)
                    if n == 4:
                        actual[v] += 1
                if n == 4:
                    break
        assert n == 4
    return counts, actual


def check():
    data = READ["read"]("probe.json.gz", DIGEST)
    results = {}
    for name, lab, row, answers in T["tours"]("5/1"):
        truth = [T["R"]["reading"](s) for s, _ in answers]
        for order in E["ORDERS"]:
            record = data[name][order]
            marks = tuple(accumulate(record["front"][str(W)]))[2:]
            if order == Q["PROBE"]:
                decisions = list(Q["decisions"](marks))
                announced = list(forecasts(marks, decisions))
                positions = score_z(announced, bytes.fromhex(record["words"][str(Z)]))
                pairs = [r for r, _ in decisions]
                assert len(pairs) == len(answers)
                assert pairs == truth
            ledger, _, windows = E["expand"](lab, row, answers, order)
            assert T["B"]["books"](ledger, row["offsets"]) == record["words"]
            READ["match"](record["front"], ledger)
            # Build the entire observed inquiry table independently from the
            # received marks. Tied endpoints are deliberately omitted.
            table = defaultdict(set)
            for k, (_, payments) in enumerate(windows):
                origin = 16 + 19 * k
                signature = tuple(
                    marks[c - 3] - origin
                    for _, v, _, _, _, c in payments
                    if v == W and 0 < marks[c - 3] - origin < 5
                )
                table[signature].add(truth[k])
            if order == Q["PROBE"]:
                assert table == {k: {v} for k, v in Q["table"]().items()}
                if name == "later":
                    A["moments"]([a for a, _ in pairs])
                    A["moments"]([b for _, b in pairs], 1)
                    assert pairs[638:640] == [(1, 2), (0, 0)]
                    assert pairs[827:829] == [(1, 0), (0, 0)]
                    # W index and Z issue count in these checks omit two earlier
                    # local entries of the respective type on each book.
                    assert row["offsets"][str(Z)] == [2, 1]
                    for j, credit, mark, anchor, issue, door in (
                        (638, 9694, 12142, 9694, 9911, 1),
                        (827, 12573, 15734, 12572, 12951, 2),
                    ):
                        assert (
                            decisions[j][1] + 2 == credit and marks[credit - 3] == mark
                        )
                        assert (
                            announced[j] == (anchor, door)
                            and positions[anchor] + 7 == issue
                        )
                    counts = Counter(pairs[:-1])
                    assert len(counts) == 9 and set(counts.values()) == {256}
                    # Give an A-only decoder its best constant door for each A.
                    best = sum(
                        max(
                            Counter(
                                door
                                for ((x, _), (_, door)) in zip(
                                    pairs[:-1], announced[:-1], strict=True
                                )
                                if x == a
                            ).values()
                        )
                        for a in range(3)
                    )
                    assert best == 1536
                stats = paths(decisions, windows, announced)
                results[name] = len(pairs), stats
            else:
                assert len(table) == 5
                assert table[(2, 3)] == {(2, 0), (2, 1), (2, 2)}
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    print(check())
