"""Replay the four prospective clock-and-ruler tests against the quiet reference books."""

from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "reciprocal.py"))
TRAIN, PREFIX = R["TRAIN"], R["PREFIX"]
ORIGINAL = R["PREFIX_FILE"].parent.parent / "same_source/books.json.gz"
PROGRAMMES = ("3", "9", "6+3", "6+9")
ALL = (F(5, 6), F(-1, 4), F(1, 24))
ECHO_FORMED = (F(3, 4), F(1, 16), F(1, 8))
ECHO_CONTROL = (F(21, 16), F(-57, 32), F(1, 8))


def clock_constraints(rows, chart, edge):
    """Allow all transfer times to vary while keeping both receipt clocks affine."""
    constraints, _ = PREFIX["dated_constraints"](rows, chart, edge, tickets=set())
    return PREFIX["reduce_forms"]([(c, q, o, a + b) for c, q, o, a, b in constraints])


def implied(original, new):
    """Test containment of the entire open feasible set, including coupled inequalities."""
    for inequality in new:
        constant, *linear = inequality
        if not any(linear):
            if constant <= 0:
                return False
            continue
        # The original strict feasible region is open. If it contains a point
        # at equality for a nonconstant form, it contains a point below zero.
        negative = tuple(-x for x in inequality)
        if R["project"](original + [negative], 1) is not None:
            return False
    return True


def budgets(text):
    return tuple(map(int, text.split("+")))


def read_arm(panel, original, arm):
    chart, sources = panel["roster"], panel["sources"]
    trial, reference = panel["trials"][arm], original["trials"][arm]
    assert trial["formation"] == reference["formation"]
    opening = trial["opening_bids"]
    assert opening == reference["opening_bids"]
    formed = arm == "C3"
    prices = (2, 1 if arm != "blank" else 2)
    assert TRAIN["SOURCE"]["price"](opening, sources, chart) == prices

    original_run = reference["continuation"]
    edge = tuple(original_run["edge"])
    assert tuple(h % 1_000_000 for h in edge) == (788046, 788043)
    original_rows = original_run["rounds"]["on_reply"]
    assert len(original_rows) == 2
    for row in original_rows:
        assert row["returned"] and row["bids"] == opening
        assert all(not row["words"].get(str(h)) for h in sources)

    all_old = R["prepare"](original_rows, original["roster"], edge)
    echo_old = R["prepare"](original_rows, original["roster"], edge, "echo")
    clock_old = clock_constraints(original_rows, original["roster"], edge)
    echo_model = ECHO_FORMED if formed else ECHO_CONTROL
    assert R["accepts"](echo_old, *echo_model)
    assert R["accepts"](all_old, *ALL) == formed
    assert (R["project"](all_old[0], 1) is None) == (not formed)
    totals = [
        0,
        0,
        0,
    ]  # answered changed programmes, answered copies, and absent returns
    all_forms, echo_forms = list(all_old[0]), list(echo_old[0])
    assert set(trial["continuation"]) == set(PROGRAMMES)
    for name in PROGRAMMES:
        run = trial["continuation"][name]
        assert tuple(run["edge"]) == edge
        assert (
            run["opening_clocks"] == original_run["opening_clocks"] == [[0, 0], [0, 0]]
        )
        rows = run["rounds"]["on_reply"]
        assert len(rows) == len(budgets(name))
        counters = defaultdict(int)
        elapsed = []
        for row in rows:
            _, span = TRAIN["read_round"](row["words"], chart, counters, edge)
            assert (span is not None) == row["returned"]
            assert row["bids"] == opening
            assert TRAIN["SOURCE"]["price"](row["bids"], sources, chart) == prices
            assert all(not row["words"].get(str(h)) for h in sources)
            elapsed.append(span)
        returned = all(row["returned"] for row in rows)
        assert returned == (formed or name != "3")
        expected = [2, 2] if formed else [1, 3]
        assert elapsed == (expected[: len(rows)] if returned else [None])
        same = [row["words"] == old["words"] for row, old in zip(rows, original_rows)]
        expected_match = {
            "3": [False],
            "9": [formed],
            "6+3": [True, False],
            "6+9": [True, True],
        }
        assert same == expected_match[name]

        clocks = clock_constraints(rows, chart, edge)
        assert implied(clock_old, clocks)
        all_now = R["prepare"](rows, chart, edge)
        all_forms.extend(all_now[0])
        if formed:
            assert R["accepts"](all_now, *ALL)
            assert implied(all_old[0], all_now[0])
        else:
            # The all-direct model was already infeasible on each original control.
            assert (R["project"](all_now[0], 1) is None) == (len(rows) == 2)
        if returned:
            echo = R["prepare"](rows, chart, edge, "echo")
            assert len(R["echo_tickets"](rows, chart, edge)) == 2 * len(rows)
            totals[int(all(same))] += 1
        else:
            assert rows[-1]["cleared"]
            # Even the unfinished pulse has one actual outward ticket. There
            # is no reply to timestamp, so no return prediction is scored here.
            _, pairs, _ = PREFIX["streams"](rows, chart, edge)
            direct = [t[1:3] for t in pairs if t[1:3] in (edge, edge[::-1])]
            assert direct == [edge]
            echo = all_now
            totals[2] += 1
        echo_forms.extend(echo[0])
        assert R["accepts"](echo, *echo_model)
        assert implied(echo_old[0], echo[0])
        print(
            arm,
            name,
            "caller receipt spans",
            elapsed,
            "original volley copies",
            same,
            "B/C bids",
            prices,
            "all direct",
            "passes" if formed else "original excluded",
            "echo",
            "passes" if returned else "outward only",
        )

    assert totals == ([2, 2, 0] if formed else [2, 1, 1])
    all_join = PREFIX["reduce_forms"](all_forms)
    echo_join = PREFIX["reduce_forms"](echo_forms)
    echo_bands = tuple(R["project"](echo_join, i) for i in (1, 2, 3))
    assert echo_bands == (
        ((F(3, 5), 1), (-1, F(3, 5)), (0, F(1, 3)))
        if formed
        else ((1, F(3, 2)), (F(-5, 2), -1), (0, F(1, 6)))
    )
    all_bands = tuple(R["project"](all_join, i) for i in (1, 2, 3))
    assert all_bands == (
        ((F(2, 3), 1), (-1, F(1, 2)), (0, F(1, 6))) if formed else (None,) * 3
    )
    return totals


def main():
    data, original = TRAIN["load"](HERE / "books.json.gz"), TRAIN["load"](ORIGINAL)
    assert set(data) == set(original) == {"14", "18"}
    for width, panel in data.items():
        ref = original[width]
        assert panel["sources"] == ref["sources"] and panel["pairs"] == ref["pairs"]
        for h in panel["roster"].keys() & ref["roster"].keys():
            assert panel["roster"][h] == ref["roster"][h]
        assert set(panel["trials"]) == set(ref["trials"]) == {"C3", "direct", "blank"}
        totals = [read_arm(panel, ref, arm) for arm in ("C3", "blank", "direct")]
        assert tuple(map(sum, zip(*totals, strict=True))) == (6, 4, 2)
        for name in PROGRAMMES:
            controls = [
                panel["trials"][a]["continuation"][name]["rounds"]["on_reply"]
                for a in ("direct", "blank")
            ]
            for direct, vacant in zip(*controls, strict=True):
                assert direct["words"] == vacant["words"]
        print(
            width,
            "6 changed answered programmes, 4 copies, 2 unanswered; "
            "no new constraint on the original clock and radar regions.",
        )
    assert data["14"] == data["18"]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
