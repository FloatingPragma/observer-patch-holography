"""Replay the two sides of the comparison from frozen local books."""

from pathlib import Path
import runpy

HERE = Path(__file__).parent / "experiments" / "settlement_accounts"


def test_pressure_and_ticket_discrepancies_at_every_cut():
    accounts = runpy.run_path(str(HERE / "accounts.py"))
    assert accounts["checks"]() == {
        "ordinary": (127, 124, 114, (54, 111, 54), 3070, 114),
        "reverse": (127, 124, 114, (54, 111, 54), 3070, 114),
        "vacancies": (162, 159, 101, (33, 99, 55), 2645, 97),
        "last": (4, 0, 1, (0, 1, 1), 0, 1),
        "level1": (1013, 1010, 474, (234, 471, 234), 77018, 474),
    }


def test_one_step_decrease_and_independent_order():
    rank = runpy.run_path(str(HERE / "rank.py"))
    assert rank["check"]() == {
        "ordinary": (6254, 76746, 4166),
        "reverse": (6254, 76746, 4166),
        "vacancies": (5387, 67986, 2846),
        "last": (1, 2568, 2514),
        "level1": (154510, 247663920, 3446206),
    }


def test_wait_prediction_on_independent_contact_clocks():
    waiting = runpy.run_path(str(HERE / "waiting.py"))
    assert waiting["private"]() == (
        {("working", 0): 109870, ("working", 1): 34214, ("working", 2): 17688,
         ("collector", 0): 5550, ("collector", 1): 174, ("collector", 2): 40},
        {("match", 0): 2698, ("match", 1): 2670, ("disconnected", 1): 12,
         ("moved", 0): 1860, ("moved", 1): 2664},
    )


def test_late_ticket_can_hide_return_funding():
    waiting = runpy.run_path(str(HERE / "waiting.py"))
    assert waiting["marked"]() == ({d: 4 for d in range(6)}, {"replacement": 20, "late": 4})


def test_one_working_door_and_no_working_door():
    budget = runpy.run_path(str(HERE / "accounts.py"))["budget"]
    assert budget(4, 2, 2, [7]) == {7: 3}
    try:
        budget(3, 0, 0, [])
    except ValueError:
        pass
    else:
        raise AssertionError("An isolated payer has no neighbour to check this account.")
