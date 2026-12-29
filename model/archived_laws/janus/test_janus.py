"""Regression checks for the Janus repair and what one receiver can read."""

import json

import pytest

from . import check
from .__main__ import main
from .fields.readings import decode
from .law import RECORDS
from .schedule import execute


@pytest.fixture(scope="module")
def archive():
    return json.loads((RECORDS / "results.json").read_text())


def test_exact_pages_and_private_launches(archive):
    # launch_test compares every journal and clock for all 96 launches
    # grouped by first public sign pair, including different private inputs.
    assert json.loads(json.dumps(check.finite_check())) == archive["exact"]
    launch = check.launch_test()
    assert launch["unique_full_histories"] == 4
    assert json.loads(json.dumps(launch)) == archive["launch"]


def test_ready_orders_reproduce_the_archived_runs(archive):
    # screen checks the books and clocks under three ready orders and
    # independently checks the received seals against contact distance.
    for run in archive["runs"]:
        level = {20: 0, 80: 1}[run["homes"]]
        replay = check.screen(level, run["seed"])
        assert json.loads(json.dumps(replay)) == run


def test_recover_directed_pages_from_one_delivered_book(archive):
    books = json.loads((RECORDS / "books.json").read_text())["runs"]
    for run in archive["runs"]:
        book = next(b for b in books if b["digest"] == run["digest"])
        seals = book["seals"]
        addresses = decode(seals)
        recovered = []
        for home, (own, _) in enumerate(seals):
            for peer, page in zip(addresses[home], own, strict=True):
                x, q, y, w = page
                assert w == x * y
                heard = seals[peer][1][addresses[peer].index(home)]
                assert heard[-1] == page
                recovered.append([home, peer, x, q, y, w])
        assert sorted(recovered) == run["pages"]


def test_reversing_dependent_questions_changes_the_answer():
    jobs = [(1, 0, 0), (5, 1, 8)]
    first = execute(0, 0, 0, jobs, (0, 1))
    second = execute(0, 0, 0, jobs, (1, 0))
    assert (first[1].w, second[1].w) == (1, -1)


@pytest.mark.parametrize("homes,seed,observer", [(20, 321, 0), (80, 881, 79)])
def test_receiver_cli(homes, seed, observer, capsys):
    books = json.loads((RECORDS / "books.json").read_text())["runs"]
    book = next(b for b in books if b["n"] == homes and b["seed"] == seed)
    args = ["--homes", str(homes), "--seed", str(seed), "--observer", str(observer)]
    main([*args, "--order", "2"])
    view = json.loads(capsys.readouterr().out)
    assert view["law"] == "Janus" and view["observer"] == observer
    assert view["exchanges"] == view["agreements"] + view["disagreements"] == 3 * homes
    assert view["disagreements"] == sum(
        w == -1 for replies, _ in book["seals"] for _, _, _, w in replies
    )
    own = book["seals"][observer][0]
    assert [[r[k] for k in "xqyw"] for r in view["replies"]] == own
    seals = 0
    for version, added in enumerate(book["arrivals"][observer], 4):
        seals += len(added)
        assert view["growth"][version - 4] == {"version": version, "seals": seals}
    assert view["growth"][-1] == {"version": view["last_version"], "seals": homes}
    assert view["mismatch_examples"]
    for example in view["mismatch_examples"]:
        assert example["x"] != example["y"] and example["w"] == -1
        row = book["seals"][example["home"]][0][example["version"] - 1]
        assert [example[k] for k in "xqyw"] == row


@pytest.mark.parametrize("observer", ["-1", "20"])
def test_invalid_observer(observer, capsys):
    with pytest.raises(SystemExit) as error:
        main(["--observer", observer])
    assert error.value.code == 2 and capsys.readouterr().out == ""
