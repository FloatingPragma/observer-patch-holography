"""Use only D's incoming payments and a local door, and H's separate earlier mark."""

from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "collect.py"))["ARMS"]
S = run_path(str(A / "predict_d.py"))
C = S["C"]
SHORT = (1, 0, 1)
ANCHORED = (1, 0, 0, 1, 0, 0, 1, 0)


def records():
    for case in C["load"]("one_unit"):
        chart = next(
            r
            for r in C["load"]("arms" + str(case["level"]))
            if r["side"] == case["side"]
            and not r["bias"]
            and not r["priority_reversed"]
        )
        for d, arm in product(range(-3, 5), ("outer", "near")):
            row = case["rows"][arm + str(d)]
            assert row["pulses"][:2] == [6, 9 if arm == "outer" else 6]
            yield chart, row, d, arm


def intake(lab, row):
    # D reads only the sources of incoming payments. It knows the two local doors.
    h, leaf = (lab["ids"][j] for j in (1, 9))
    assert lab["priority"][8][:2] == [h, leaf]
    route = (lab["near"][8].index(leaf) - lab["near"][8].index(h)) % 3
    incoming = [b for b in bytes.fromhex(row["words"][8]) if b >= 3]
    assert set(incoming) == {3, 4}
    begins = [k for k, b in enumerate(incoming) if b == 3]
    assert len(begins) > 94
    return tuple(
        j - i - 1 for i, j in zip(begins[:94], begins[1:95], strict=True)
    ), route


def mark(values, origin, side):
    assert len(values) == 8 and sum(values) == 1
    return origin + (values.index(1) + 2 * (side - 1)) % 8


def check():
    trials = matches = separated = aliases = 0
    alternatives = {}
    for lab, row, _, arm in records():
        incoming, side = intake(lab, row)
        earlier = C["buyer"](lab, row, 1, 94)[1][1]
        forecasts = []
        for i in range(79, 87):
            window = incoming[i : i + 8]
            d = mark(window, i, side)
            (h,) = (j for j in range(i, i + 8) if earlier[j - 2 : j + 1] == SHORT)
            assert d == h
            forecasts.append(d)
            # Withhold the door. Match on the same incoming strip and destination.
            alternatives.setdefault((window, arm), set()).add(side)
        # The offset is from the second reply of 101, before the new operation.
        advance = 3 if arm == "outer" else 0
        answer = tuple(ANCHORED[(j + advance) % 8] for j in range(32))
        rival = tuple(ANCHORED[(j + 3 - advance) % 8] for j in range(32))
        assert answer != rival
        own = S["local"](lab, row, 8, 190)[0]
        other = C["buyer"](lab, row, 1, 190)[1][1]
        assert own[143:189] == other[143:189]
        for i, d in enumerate(forecasts, 79):
            assert own[d + 64 : d + 96] == answer
            wrong = mark(incoming[i : i + 8], i, 3 - side)
            assert own[wrong + 64 : wrong + 96] != answer
            for h in forecasts:
                assert abs(d - h) in (0, 8)
                assert other[h + 64 : h + 96] == answer
                aliases += int(d != h)
                matches += 1
        separated += len(set(forecasts)) == 2
        trials += 1
    assert trials == 64 and matches == 4096 and aliases > 0
    assert len(alternatives) == 16 and all(s == {1, 2} for s in alternatives.values())
    print(
        trials,
        "runs",
        matches,
        "pairs of local starts",
        aliases,
        "distinct occurrences",
        separated,
        "runs with distinct occurrences",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
