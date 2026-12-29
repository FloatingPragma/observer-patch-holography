"""Read the caller, target, and pilot independently on the archived inquiry cut."""

from collections import defaultdict
from pathlib import Path
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
decode = runpy.run_path(str(HERE.parent / "read.py"))["decode"]
CALLER, TARGET, PILOT = 2035, 2044, 2038


def two_questions(journal):
    groups = []
    for incoming, peer, credit in journal:
        if incoming:
            assert peer == CALLER and credit == len(groups) + 1
            groups.append([])
        else:
            assert credit == len(groups) and groups
            groups[-1].append(peer)
    assert len(groups) == 2
    return groups


def read():
    with gzip.open(HERE / "books.json.gz", "rt") as stream:
        archive = json.load(stream)
    roster, cases = archive["roster"], archive["cases"]
    assert len(roster) == 10 and TARGET not in roster[str(PILOT)]
    pilot_turn = roster[str(PILOT)]
    target_turn = roster[str(TARGET)]
    assert pilot_turn[0] == target_turn[-1] == CALLER
    panels = defaultdict(set)
    for name, trial in cases.items():
        before = decode(trial["prepare"], roster)
        assert not before.get(PILOT)
        rows = decode(trial["inquiry"], roster)
        turns = []
        for group in two_questions(rows[PILOT]):
            m = group.count(CALLER)
            assert group == pilot_turn * m
            turns.append(m)
        first, second = turns
        assert first in (1, 2, 3) and second == 3

        # The pilot's first count predicts the target's first payout and
        # the number and directions of payouts up to each reply.
        assert two_questions(rows[TARGET]) == [target_turn[-first:], target_turn]
        # Check the real two-way contact ordinals at the caller's side.
        caller = rows[CALLER]
        incoming = [p for inc, p, _ in caller if inc]
        assert incoming == [PILOT] * first + [TARGET] + [PILOT] * second + [TARGET]
        questions = [c for inc, p, c in caller if not inc and p == TARGET]
        answers = [c for inc, p, c in caller if inc and p == TARGET]
        markers = [c for inc, p, c in caller if not inc and p == PILOT]
        assert questions == markers and len(questions) == len(answers) == 2
        s, r = questions[1] - questions[0], answers[1] - answers[0]
        assert (s - first, r - second) == (1, 1)

        panel = tuple(trial["inquiry"].get(site, "") for site in sorted(roster))
        panels[panel].add(name)

    groups = {frozenset(names) for names in panels.values()}
    expected = [
        {"spend/0/0", "spend/3/0", "spend/6/0"} | {f"store/{d}/0" for d in range(8)},
        {"spend/0/1", "spend/1/0", "spend/4/0", "spend/7/0"},
        {"spend/0/2", "spend/2/0", "spend/5/0"},
    ]
    assert groups == {frozenset(group) for group in expected}
    # Unlike the pilot, the caller could use its earlier receipts as a dose hint.
    for dose, name in zip((0, 1, 4, 7), sorted(expected[1]), strict=True):
        prep = decode(cases[name]["prepare"], roster)
        assert sum(inc for inc, _, _ in prep.get(CALLER, [])) == (dose + 2) // 3
    print("18 inquiries: pilot turns predict every target payout through both replies.")
    print("Removing matched pilot receipts leaves intervals (1, 1) throughout.")
    print("The complete ten-station inquiry panels have class sizes 11, 4, 3.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read()
