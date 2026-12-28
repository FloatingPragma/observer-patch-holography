"""Decode the paid answer from bilateral journals and test six causal comparisons."""

import argparse
from collections import Counter
from itertools import permutations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "radar_returns"))
from read_returns import SURVEY, after_source, book, load, possible_echoes
from read_survey import CUT, incidence

PAIRS = set(permutations((4, 15, 30), 2))


def joint_words(first, last):
    return {h: first.get(h, b"") + last.get(h, b"") for h in first.keys() | last.keys()}


def available(state, words):
    events, _, _, sent, hit, _, _ = incidence(state, words)
    return possible_echoes(events, sent, hit) & PAIRS


def decode(state, arm, mode):
    events, _, _, sent, hit, _, _ = incidence(state, book(arm["words"]))
    assert sent.keys() == hit.keys()
    balances = Counter({15: arm["grantAt15"]})
    edges = {}
    for t, i in sent.items():
        give, take = events[i], events[hit[t]]
        pair = give[0], take[0]
        assert pair not in edges
        balances[give[0]] -= 1
        balances[take[0]] += 1
        assert give[5] == take[5]
        edges[pair] = dict(ticket=t, issue=give[:3], receipt=take[:3])
    assert {str(h): n for h, n in balances.items() if n} == arm["retained"]
    directions = [state[15]["near"][e[3]] for e in events if e[0] == 15 and e[3] < 3]
    assert arm["grantAt15"] == (2 if mode == "short" else 3)
    assert directions == [30, 28, 4][: arm["grantAt15"]]
    question, answer = edges.get((15, 4)), edges.get((4, 15))
    assert (question is not None) == (mode != "short")
    assert (answer is not None) == (mode == "answer")
    report = dict(question=question, answer=answer)
    if answer:
        start, middle = question["issue"], question["receipt"]
        reply, end = answer["issue"], answer["receipt"]
        assert (start[0], middle[0], reply[0], end[0]) == (15, 4, 4, 15)
        assert start[1] + 1 == end[1] and middle[1] + 1 == reply[1]
        report["callerCredits"] = end[2] - start[2]
        report["responderCredits"] = reply[2] - middle[2]
        assert (report["callerCredits"], report["responderCredits"]) == (1, 0)
    return report


def audit():
    source = load(CUT / "nested_sources/books-202-1501.json.gz")
    surveys = load(SURVEY / "books.json.gz")
    archive = json.loads((HERE / "books.json").read_text())
    sites = {int(h): row for h, row in source["sites"].items()}
    assert set(archive) == {"0", "9", "1", "8"}
    snapshots = []
    for m, row in archive.items():
        state = after_source(
            sites, book(source["modes"]["location"]["runs"][m]["words"])
        )
        prefix = book(surveys[f"1501/{m}"]["union"])
        end = after_source(state, prefix)
        prior = available(state, prefix)
        assert prior == PAIRS - {(15, 4)}
        assert set(row) == {"answer", "hold", "short"}
        readings = {}
        for mode, arm in row.items():
            reading = decode(end, arm, mode)
            possible = available(state, joint_words(prefix, book(arm["words"])))
            assert possible == (PAIRS if mode == "answer" else prior)
            reading["possiblePairs"] = sorted(possible)
            readings[mode] = reading
        assert readings["answer"]["question"] == readings["hold"]["question"]
        snapshots.append(readings)
    assert all(rows == snapshots[0] for rows in snapshots)
    return dict(masks=[0, 9, 1, 8], priorPairs=sorted(prior), eachMask=snapshots[0])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = json.dumps(audit(), indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(data)
    assert path.read_text() == data
    print(
        "Four paid answers, eight controls and twelve combined causal orders checked."
    )
