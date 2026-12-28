"""Acquire a matched three-message comparison from one freely released surplus."""

import argparse
from collections import deque
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
sys.path.insert(0, str(LAW))
from engine import Settlement, prepare

ADA, BEA, SOURCE = 0, 5, 8
MARKS = (1, 2, 3)


def distances(graph, root, radius):
    distance = {root: 0}
    queue = deque([root])
    while queue:
        u = queue.popleft()
        if distance[u] < radius:
            for v in graph[u]:
                if v not in distance:
                    distance[v] = distance[u] + 1
                    queue.append(v)
    return distance


def find_preparations(mesh, indirect):
    graph = mesh.near.tolist()
    region = distances(graph, ADA, 4)
    for length in range(1, 22):
        answers = {}
        first, ready = {}, {}
        path = [SOURCE]

        def visit(u, steps, clock):
            if u == BEA:
                if (
                    steps == length
                    and path[-2] == ADA
                    and clock in MARKS
                    and clock not in answers
                ):
                    hands, route = first.copy(), path.copy()
                    if indirect:
                        hands[5] = graph[5].index(12)
                        hands[12] = graph[12].index(27)
                        route.extend([12, 27])
                    answers[clock] = hands, route
                return
            if indirect and u in (12, 27):
                return
            if u not in region or steps + region[u] + 1 > length or clock > max(MARKS):
                return
            fresh = u not in first
            previous = ready.get(u)
            for side in range(3) if fresh else (previous,):
                if fresh:
                    first[u] = side
                v = graph[u][side]
                ready[u] = (side + 1) % 3
                path.append(v)
                visit(v, steps + 1, clock + int(v == ADA))
                path.pop()
                if fresh:
                    del first[u], ready[u]
                else:
                    ready[u] = previous
                if len(answers) == len(MARKS):
                    return

        visit(SOURCE, 0, 0)
        if len(answers) == len(MARKS):
            return answers
    raise RuntimeError("No matched single-unit preparations found")


def acquire(seed, hands, forecast):
    opening = prepare(202, 1, seed=seed, stock=1)
    receiver = forecast[-1]
    assert receiver not in hands and receiver % 2 == 1
    opening.bea = receiver
    opening.stock[SOURCE] += 1
    for u, side in hands.items():
        opening.hand[u] = side
    bank = Settlement(opening)
    # The observer's stop is its first receipt. The half-service counter only
    # bounds acquisition and never supplies a clock reading to the decoder.
    while not bank.credit[receiver]:
        assert not bank.settled
        bank.advance(limit=1)
    assert bank.stock[receiver] == 2
    # At this stop exactly one extra is on the bank, only at the named receiver.
    assert all(bank.stock[opening.active] >= 1)
    assert (bank.stock[opening.active] - 1).sum() == 1
    observed = [SOURCE]
    used = {}
    credits = {}
    tickets = []
    for want in forecast[1:]:
        u = observed[-1]
        index = used.get(u, 0)
        word = int(bank.words(u)[index])
        side = word & 7
        assert side < 3
        v = int(bank.near[u, side])
        assert v == want
        j = used.get(v, 0)
        receipt = int(bank.words(v)[j])
        assert (receipt & 7) >= 3 and int(bank.priority[v, (receipt & 7) - 3]) == u
        assert word >> 3 == receipt >> 3
        used[u], used[v] = index + 1, j + 1
        credits[v] = credits.get(v, 0) + 1
        tickets.append([u, index + 1, side, v, j + 1, credits[v], word >> 3])
        observed.append(v)
    assert sum(used.values()) == int(bank.debit.sum() + bank.credit.sum())
    bea = list(bank.journal(receiver))
    ada = list(bank.journal(ADA))[-1]
    assert len(bea) == 2
    if receiver == BEA:
        assert bea[1]["contact"] == ada["contact"]
    else:
        assert "peerFirstGateway" not in bea[1]
        assert bea[1]["contact"] == list(bank.journal(12))[-1]["contact"]
    assert ada["contact"][1:] == [1, 1]
    assert ada["clock"]["credit"] == bea[1]["latestForeignCredit"] == credits[ADA]
    assert bea[1]["clock"]["credit"] == 1 and bea[1]["packetLabels"] == 0
    return dict(
        tickets=tickets,
        adaIssue=ada,
        receiverJournal=bea,
        receiverWord=int(bank.words(receiver)[0]),
    )


def experiment(indirect):
    base = prepare(202, 1, seed=1499, stock=1)
    configs = find_preparations(base, indirect)
    assert len({len(route) for _, route in configs.values()}) == 1
    data = {}
    for seed in (1499, 1501):
        runs, blind, compact = {}, [], []
        for mark in MARKS:
            hands, route = configs[mark]
            record = acquire(seed, hands, route)
            assert record["receiverJournal"][1]["latestForeignCredit"] == mark
            stripped = deepcopy(record["receiverJournal"])
            del stripped[1]["latestForeignCredit"]
            blind.append(stripped)
            compact.append(deepcopy(stripped))
            compact[-1][1].pop("peerFirstGateway", None)
            runs[mark] = record
        if indirect:
            assert blind[0] == blind[1] == blind[2]
        else:
            assert [row[1]["peerFirstGateway"] for row in blind] == [1, 0, 7]
        assert compact[0] == compact[1] == compact[2]
        hands, route = configs[1]
        for label in MARKS:
            assert acquire(seed, hands, route) == runs[1]
        data[seed] = dict(
            runs=runs,
            markHiddenSuccess="1/3" if indirect else "1",
            compactGuessSuccess="1/3",
            sameOpeningMarks=[1, 1, 1],
        )
    return dict(
        source=SOURCE,
        emittingClock=ADA,
        receiver=27 if indirect else BEA,
        patchSHA256=sha256(
            (LAW / "data/L202-321-equal-stock-original.npz").read_bytes()
        ).hexdigest(),
        initialHandsAndForecasts={
            k: dict(hands=h, route=r) for k, (h, r) in configs.items()
        },
        matchedTransfers=len(configs[1][1]) - 1,
        trials=data,
        fullGuessSuccess="1",
        maxPolarizationOnlySuccess="2/3",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    result = {
        name: experiment(flag) for name, flag in (("direct", False), ("indirect", True))
    }
    raw = json.dumps(result, indent=2) + "\n"
    target = HERE / "readings.json"
    if args.record:
        target.write_text(raw)
    else:
        assert target.read_text() == raw
    for name, run in result.items():
        print(
            name,
            run["matchedTransfers"],
            "transfers; marks",
            MARKS,
            "seeds",
            list(run["trials"]),
        )
