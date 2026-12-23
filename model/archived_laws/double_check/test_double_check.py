"""Checks of Double Check on small spheres. Each test names the level it reads."""

import json

import pytest

from model.archived_laws.return_vote import frames as vote_frames
from model.archived_laws.return_vote import screen as vote_screen

from . import fast, run, textbook
from .law import Sphere
from .records import Kept, Stored, question
from .screen import FACES, Screen, refine


@pytest.fixture(scope="module")
def receipts():
    return json.loads(json.dumps(run.receipts()))


def test_the_screen_is_return_votes():
    assert tuple(map(tuple, vote_frames.faces)) == FACES
    ours, _ = refine(list(FACES))
    theirs, _ = vote_screen._refine([tuple(f) for f in FACES])
    assert [tuple(t) for t in ours] == [tuple(t) for t in theirs]
    for level, homes in ((0, 20), (1, 80), (2, 320)):
        s = Screen.icosahedral(level)
        assert (s.n_homes, s.n_sides, s.n_corners) == (homes, 3 * homes // 2, homes // 2 + 2)
        assert sorted({len(x) for x in s.corner_sides}) == ([5] if level == 0 else [5, 6])


def test_receipts_are_reproduced(receipts):
    assert receipts == json.loads((run.RECORDS / "receipts.json").read_text())


def test_python_journals_equal_the_stored_runs_of_the_c_sampler(receipts):
    """Substrate. The large settlements were made by settle.c. Its journals carry these digests."""
    stored = json.loads((run.RECORDS / "settled.json").read_text())["runs"]
    for name, row in receipts["journals"].items():
        level, seed = name.split()[1], name.split()[3]
        theirs = stored[f"L{level}"][seed]
        assert theirs["journal_sha256"] == row["journal_sha256"]
        assert theirs["activations"] == row["activations"]


def test_memory_agrees_with_the_textbook_rules():
    """Calculation on the law: probabilities, signs and the memory after every question."""
    got = textbook.against_textbook("tetrahedron", 120, 7)
    assert got["fresh"] + got["certain"] == 120 and got["patches_checked"] > 10


def test_two_stored_signs_give_the_same_records_when_two_ways_are_asked():
    """Calculation on the law: the exact probability of every next answer."""
    settled, unsettled = fast.equivalence("tetrahedron", 120, 3, "law")
    assert settled and unsettled
    settled, unsettled = fast.equivalence("tetrahedron", 60, 3, "any")
    assert settled and unsettled


def test_an_unsettled_question_is_fair_and_then_repeats():
    """2a: one side, asked again in the same way and then in another way."""
    plus = 0
    for r in range(400):
        m = Kept(3, seed=f"fair/{r}")
        first, fresh = m.ask(question(turn=(0,)))
        assert fresh
        assert m.ask(question(turn=(0,))) == (first, False)
        _, fresh = m.ask(question(agree=(0,)))
        assert fresh
        _, fresh = m.ask(question(turn=(0,)))
        assert fresh                       # the first answer was erased by the second way
        plus += first == 1
    assert 160 < plus < 240


def test_settles_from_an_empty_memory_and_stays(receipts):
    """Substrate: every check passes, the memory holds one kept answer per side, nothing is drawn afterwards."""
    for row in receipts["kept_settlement_20_homes"]:
        assert row["kept_answers"] == row["sides"] == 30
        assert row["fresh_answers_in_5_more_sweeps"] == 0


def test_three_ways_exceed_stored_answers(receipts):
    """2a: three sides that share no home each draw one of two ways."""
    kept, stored = receipts["three_ways_80_homes"]["kept"], receipts["three_ways_80_homes"]["stored"]
    assert kept["unordered"] and stored["unordered"]
    assert kept["sum"] == 4.0                 # every product has the predicted sign
    assert abs(stored["sum"]) <= 2.0          # answers that exist before the question
    for key, sign in (("AAA", 1), ("BBA", -1), ("ABB", -1), ("BAB", -1)):
        total, trials = kept["table"][key]
        assert total == sign * trials


def test_a_rim_reads_what_is_inside(receipts):
    """2a for the readings, substrate for the open questions."""
    b = receipts["boundary_80_homes"]
    for key in ("vote_around_a_region_equals_parity_of_reversed_corners_inside",
                "joint_turn_of_a_rim_equals_parity_of_odd_homes_inside",
                "on_discs_open_questions_equal_outward_rim_corners_minus_one"):
        assert b[key][0] == b[key][1] > 0
    assert b["no_check_changed_by_these_readings"]
    assert b["discs_where_every_rim_corner_leads_outside"] == b["of_those_open_questions_equal_rim_sides_minus_one"] > 0


def test_failed_checks_come_and_go_in_pairs(receipts):
    """Substrate: a prepared pair stays a pair of one kind until the two meet."""
    for row in receipts["pair_80_homes"].values():
        assert row["two_or_none"] and row["most_at_once"] == 2 and row["other_kind_failed"] == 0


def test_no_single_failed_check():
    """Substrate: the checks of one kind multiply to 'unchanged', so an odd number cannot fail."""
    for memory in (Kept, Stored):
        s = Sphere(0, seed="parity", memory=memory, record=False)
        for _ in range(30):
            s.sweep()
            corners, homes = s.truth()
            if None not in corners and None not in homes:
                assert sum(v == -1 for v in corners) % 2 == 0
                assert sum(v == -1 for v in homes) % 2 == 0


def test_asking_the_third_way_separates_the_two_accounts():
    """2a: two sides compared both ways. Kept answers give -1 for the third way, stored answers +1."""
    for r in range(20):
        kept, stored = Kept(2, seed=r), Stored(2, seed=r)
        for m in (kept, stored):
            a, _ = m.ask(question(turn=(0, 1)))
            b, _ = m.ask(question(agree=(0, 1)))
            c, _ = m.ask(question(both=(0, 1)))
            assert c == (-a * b if m is kept else a * b)
