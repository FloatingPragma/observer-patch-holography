"""Predict from the two visible receipts first and then unseal the third work test."""

from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from outlets.three_captures.read import append_books, read, verify_case


def observed_original(panel, witnesses, author):
    decisions = []
    for station in witnesses:
        local = panel[str(station)]
        opening, event = local["journal"]
        assert opening["kind"] == "opening" and event["kind"] == "credit"
        assert event["clock"]["credit"] == 1
        decisions.append([0, 1, author, 1] in local["originals"])
    assert decisions[0] == decisions[1]
    return decisions[0]


def schedules():
    # Enumerate stage assignments independently of the acquisition's permutations.
    available = set()
    for ranks in product(range(3), repeat=3):
        if set(ranks) != set(range(max(ranks) + 1)):
            continue
        available.add(
            "/".join(
                "".join(str(i) for i, r in enumerate(ranks) if r == j)
                for j in range(max(ranks) + 1)
            )
        )
    assert len(available) == 13
    return available


def score():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    mounts = {f"{h}/{r}/{p}" for h in (1841, 330) for r in range(3) for p in range(2)}
    assert set(archive) == mounts
    orders = schedules()
    counts = Counter()
    confirmations = {}
    for mounting, bank in sorted(archive.items()):
        sites, roster, trials = bank["sites"], bank["rosters"], bank["trials"]
        names = orders | {"12", "1/2", "2/1"}
        assert set(trials) == names
        hidden = sites["traps"][0]
        first_payee = sites["tasks"][0]
        visible = sites["tasks"][1:]
        # The visible reader never receives the schedule, funding or hidden lab.
        predicts_paid = {
            key: observed_original(t["panel"], visible, sites["relays"][0])
            for key, t in trials.items()
        }
        for name, trial in trials.items():
            groups = [[int(c) for c in group] for group in name.split("/")]
            assert trial["admissions"] == [
                [sites["inputs"][i] for i in group] for group in groups
            ]
            history = verify_case(sites, roster, trial, True)
            assert set(trial["panel"]) == {
                str(u) for u in [*visible, *sites["traps"][1:]]
            }
            science = append_books(*trial["flight"])
            first, _ = read(trial["query"], roster, science)
            # A second grant behind the seal yields a positive ticket on both arms.
            prior = append_books(science, trial["query"])
            conf, obs = read(trial["confirmation"], roster, prior)
            assert conf.total() == 1
            ((payer, second_payee),) = conf
            assert payer == hidden and obs[second_payee][0][0]
            doors = roster[str(hidden)][0]
            next_payee = doors[(doors.index(first_payee) + 1) % 3]
            outcome = second_payee == next_payee
            assert second_payee == (next_payee if outcome else first_payee)
            assert (
                outcome
                == bool(first[hidden, first_payee])
                == (hidden in history["deposits"])
            )
            assert len(history["deposits"]) == (3 if outcome else 2)
            stamp = predicts_paid[name]
            if name not in orders:
                assert not stamp and not outcome
                counts["distinctParentDeleted"] += 1
                continue
            assert outcome and stamp == (0 in groups[0])
            if stamp:
                counts["positiveForecasts"] += 1
            else:
                blank = "/".join(
                    "".join(str(i) for i in group if i)
                    for group in groups
                    if any(group)
                )
                assert not predicts_paid[blank]
                assert trial["panel"] == trials[blank]["panel"]
                counts["indistinguishableLatePairs"] += 1
            counts["parentPresent"] += 1
        assert predicts_paid["012"] and not predicts_paid["12"]
        counts["jointBinaryForecasts"] += 2
        confirmations[mounting] = dict(
            visibleWitnesses=visible,
            hiddenTrap=hidden,
            secondPayeeWhenEmpty=first_payee,
            secondPayeeWhenFilled=next_payee,
        )
    assert counts == Counter(
        positiveForecasts=72,
        indistinguishableLatePairs=84,
        parentPresent=156,
        distinctParentDeleted=36,
        jointBinaryForecasts=24,
    )
    return dict(comparisons=dict(counts), confirmations=confirmations)


if __name__ == "__main__":
    result = json.dumps(score(), sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if sys.argv[1:] == ["--record"]:
        path.write_text(result)
    assert path.read_text() == result
    print(
        "72 warranted hidden-work forecasts; 84 late-parent pairs with identical four-observer panels; all hidden outcomes confirmed by positive payments."
    )
