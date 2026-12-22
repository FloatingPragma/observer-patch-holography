"""Two native executions with the same local lists and different cuts at cancellation."""

from itertools import pairwise
import json
from math import prod
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ...receipts import same
from . import balance, launch

OUT = Path(__file__).with_suffix(".json")
PATH = (0, 4, 7, 16, 6, 0, 1, 2, 9, 18, 13)


def run(early):
    sim = launch.opening(0, 1)
    sim.hands[0] = (np.eye(5)[0] + np.eye(5)[3]) / np.sqrt(2)
    actions = [event(sim, sorted((i, j)), int(i > j)) for i, j in pairwise(PATH)]
    actions.insert(6 if early else len(actions), law.Opportunity("face", 11, 3))
    local = [[] for _ in range(20)]
    events = []
    paid = index = 0
    chance = 1.0
    for op in actions:
        homes = sim.actors(op)
        face = op.kind == "face"
        strict = 13 in homes
        key = [0] * len(homes)
        if not face and not strict:
            key.extend([2, 4])
        rng = Branch(key)
        record, answers = sim.compare(op, rng)
        chance *= prod(
            r["probabilities"][k] for r, k in zip(answers, rng.indices, strict=True)
        )
        chance *= law.OFFER_WEIGHTS[int(face)] / 60
        prev = [(h, len(local[h])) for h in homes]
        for h in homes:
            local[h].append(
                (prev, record, [a["answer"] for a in answers if a["home"] == h])
            )
        row = [launch.KINDS.index(op.kind), int(op.index), 2 ** len(homes) - 1]
        a, b = record["before"], record["after"]
        if face:
            assert record["outcome"] == "released"
            w = (sum(b["reserve2"]) - sum(a["reserve2"])) // 2
            paid += w
            row.extend([op.choice, w])
        else:
            f = b["load"][0] - a["load"][0]
            index += f * a["electric"][0]
            if strict:
                assert record["outcome"] == "strict"
                row.append(0)
                cut = dict(E=int(sim.electric @ sim.electric), paid=paid)
            else:
                assert record["outcome"] == "odd"
                row.extend(
                    [
                        1,
                        a["load"].index(2),
                        (sum(a["reserve2"]) - sum(b["reserve2"])) // 2,
                    ]
                )
        events.append(row)
    meet, m, bill, groups, receipts = balance.classify(events, 1)
    K = m + 1 + 2 * index + bill
    settled = int(sim.electric @ sim.electric)
    assert chance > 0 and meet == 13 and index == bill == 0 and m == 9
    assert K == 10 == cut["E"] + cut["paid"] == settled + paid
    assert max(abs(sim.cycles.T @ sim.electric)) <= 2 and np.all(sim.load == 1)
    assert balance.locate(sim.electric.tolist(), 1) == "0-1-2-9-18-13"
    assert receipts == [["unordered", 7, 3, 11, 5]]
    sim.check()
    return (
        local,
        cut,
        dict(
            K=K,
            index=index,
            settled=settled,
            paid=paid,
            groups=groups,
            receipts=receipts,
            word=float(chance),
        ),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    first, early, common = run(True)
    second, late, other = run(False)
    assert first == second and same(common, other)
    assert abs(common["word"] / other["word"] - 1) < 1e-12
    assert early["E"] == 5 and late["E"] == 10
    return dict(**common, early=early, late=late, local_lists=len(first))


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Order comparison changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
