"""Withhold D and H. Predict D's individual replies from C and two P counts."""

from pathlib import Path
from runpy import run_path

S = run_path(str(Path(__file__).with_name("check_single.py")))
C = S["C"]


def local(lab, row, i, last):
    # A branch station can mark an interval by two successive receipts
    # from H and check its own outgoing door in between.
    h = lab["ids"][1]
    incoming = 3 + lab["priority"][i].index(h)
    outgoing = lab["near"][i].index(h)
    tape = bytes.fromhex(row["words"][i])
    starts = [k for k, v in enumerate(tape) if v == incoming][: last + 1]
    assert len(starts) == last + 1
    return tuple(
        tape[a + 1 : b].count(outgoing) for a, b in zip(starts, starts[1:])
    ), tape[: starts[last] + 1]


def predict(reports, own, outer):
    phase = S["INDEX"][reports]
    delta = (3 if outer else 0) - (phase + 1)
    # own begins at group 80. Predict groups 144 through 189.
    return tuple(own[(i + delta) % 8] for i in range(46))


def sign(word, i):
    assert 0 <= i <= len(word) - 4
    v = sum(word[i : i + 4]) - 1
    assert v in (0, 1)
    return v


def test():
    seen = 0
    trials = 0
    for case in C["load"]("one_unit"):
        lab = next(
            x
            for x in C["load"]("arms" + str(case["level"]))
            if x["side"] == case["side"]
            and not x["priority_reversed"]
            and not x["bias"]
        )
        assert lab["ids"] == case["ids"]
        for turn in ("outer", "near"):
            same = set()
            answers = set()
            for d in range(-3, 5):
                row = case["rows"][turn + str(d)]
                assert row["pulses"][:2] == [6, 9 if turn == "outer" else 6]
                # For the forecast, P ends at H contact 119 and C at 88.
                marks = C["buyer"](lab, row, 0, 119)[0][:120]
                reports = tuple(S["p_read"](marks, 16 + 64 * j) for j in range(2))
                own, _ = local(lab, row, 6, 87)
                target = predict(reports, own[79:87], turn == "outer")

                # Open the reserved readers only now.
                out, _ = local(lab, row, 8, 190)
                _, (_, received) = C["buyer"](lab, row, 1, 190)
                assert out[143:190] == received[143:190]
                assert out[143:189] == target
                if d <= 0:
                    same.add(local(lab, row, 6, 127)[1])
                    answers.add(target)
                for q in range(8):
                    # Change the first matched start by q. A one-contact
                    # mistake at D is visible at six of the eight signs.
                    indices = range(q, q + 40, 5)
                    correct = [sign(target, i) for i in indices]
                    shifted = [sign(out, 143 + i + 1) for i in indices]
                    assert sorted(correct) == sorted(shifted) == [0] * 4 + [1] * 4
                    assert (
                        sum(a != b for a, b in zip(correct, shifted, strict=True)) == 6
                    )
                seen += len(target)
                trials += 1
            assert len(same) == 1 and len(answers) == 4
    assert (trials, seen) == (64, 2944)
    print(trials, "branch predictions,", seen, "individual returns at both D and H")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    test()
