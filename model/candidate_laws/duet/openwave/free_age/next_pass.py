"""Next question at a visited neighbour with all earlier detector answers summed."""

from copy import deepcopy
import json
import gzip
from hashlib import sha256
from math import exp, log
from pathlib import Path

import numpy as np
from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same
from . import price_calibration, delay, guided, carrier

RECEIPT = Path(__file__).with_suffix(".json")


def outcomes(sim, op):
    # Only the two required approvals select the travel record.
    result = []
    mass = None
    for w in range(3):
        draft = deepcopy(sim)
        rec, answers = draft.compare(op, Branch((0, 0, w)))
        assert rec["outcome"] == "odd" and len(answers) == 4
        mass = answers[0]["probabilities"][0] * answers[1]["probabilities"][0]
        for t, p in enumerate(answers[3]["probabilities"]):
            if p < 1e-24:
                # Algebraic zeros of the upper doublet, with roundoff.
                assert t in (1, 2)
                continue
            target = deepcopy(sim)
            _, actual = target.compare(op, Branch((0, 0, w, t)))
            assert actual[3]["answer"] == t
            result.append((mass * actual[2]["probabilities"][w] * p, t, target))
    assert abs(sum(row[0] for row in result) - mass) < 1e-12
    return result


def tag_ready(tag, price=3.5):
    p = [exp(-law.BETA * (price - g)) for g in (0, 1, law.GAMMA)]
    return [(p[0] + p[2]) / 2, p[1], p[1], (p[0] + p[2]) / 2, p[2]][tag]


def visit(sign, via, ray):
    start = price_calibration.opening(sign)
    start.hands[0] = np.eye(5)[ray]
    first = event(start, (0, via), int(sign < 0))
    second = event(start, (0, via), int(sign > 0))
    tags = np.zeros(5)
    joint = np.zeros((2, 3))
    for m, _, sim in outcomes(start, first):
        for n, tag, final in outcomes(sim, second):
            assert (final.reserve2 == start.reserve2).all()
            assert (final.load == start.load).all()
            assert not final.electric.any()
            tags[tag] += m * n
            for i, destination in enumerate((4, 6)):
                query = event(final, (0, destination), int(sign < 0))
                rec, answers = deepcopy(final).compare(query, Branch((0, 0)))
                assert rec["outcome"] == "odd" and rec["after"]["load"][1] == 1 + sign
                p, q = [ans["probabilities"][0] for ans in answers[:2]]
                assert abs(q - tag_ready(tag if destination == via else 4)) < 1e-12
                joint[i] += m * n * np.array([p, q, p * q])
    approved = float(tags.sum())
    tags /= approved
    joint /= approved
    assert tags[4] > 0 and tags[4] < 1
    assert abs(joint[0, 0] - joint[1, 0]) < 1e-12
    assert np.max(abs(joint[:, 0] * joint[:, 1] - joint[:, 2])) < 1e-12
    seen, other = joint if via == 4 else joint[::-1]
    predicted = sum(weight * tag_ready(t) for t, weight in enumerate(tags))
    assert abs(seen[1] - predicted) < 1e-12
    return dict(
        approved=approved,
        tags=tags.tolist(),
        at_0=float(seen[0]),
        neighbour_ready=[float(seen[1]), float(other[1])],
        move=[float(seen[2]), float(other[2])],
    )


def following():
    raw = gzip.decompress(delay.PATH.read_bytes())
    assert sha256(raw).hexdigest() == guided.PIN
    starts = json.loads(raw)
    edge = law.graph()[0].pair.tolist().index([0, 4])
    counts = np.zeros((5, 2), int)
    strata = {}
    for sign, rows, _ in starts:
        hits = [i for i, x in enumerate(rows) if len(x) == 9]
        assert len(hits) == 6
        for leg, index in enumerate((hits[1], hits[3]), 1):
            previous = rows[index]
            assert previous[:4] == [0, edge, int(sign > 0), 3] and previous[6] == [7, 7]
            tag = previous[-1]
            question = rows[index + 1]
            assert question[:3] == [0, edge, int(sign < 0)] and question[5] == [7, 7]
            y = (question[3] >> 1) & 1
            counts[tag, 1 - y] += 1
            group = strata.setdefault(f"{sign}/{leg}", [0, 0, 0.0])
            group[1 - y] += 1
            p = tag_ready(tag)
            group[2] += log(p if y else 1 - p)
    assert counts.sum() == 4096
    baseline = tag_ready(4)
    gain = 0.0
    predicted = 0.0
    for i, (yes, no) in enumerate(counts):
        p = tag_ready(i)
        gain += yes * log(p / baseline) + no * log((1 - p) / (1 - baseline))
        predicted += p * (yes + no)
    by_leg = sum(
        lik - y * log(y / (y + n)) - n * log(n / (y + n))
        for y, n, lik in strata.values()
    )
    return dict(
        by_sign_and_leg=strata,
        log_gain_vs_fitted=by_leg,
        sha256=guided.PIN,
        ready_wait=counts.tolist(),
        ready=int(counts[:, 0].sum()),
        tag_forecast=float(predicted),
        blank_forecast=float(baseline * counts.sum()),
        log_gain=float(gain),
    )


def unrestricted():
    pairs, faces, _ = carrier.apparatus()
    counts = {}
    strata = {}
    lost = total = tail = 0
    for sign, rows, after in carrier.books():
        pending = {}
        holder = 0
        for i, row in enumerate(rows + after):
            kind, k, _, mask, _, before, paid = row[:7]
            participants = (pairs, faces, pairs)[kind][k]
            for j, h in enumerate(participants):
                if h not in pending:
                    continue
                tag, price = pending.pop(h)
                assert before[j] == price
                tail += int(i >= len(rows))
                y = (mask >> j) & 1
                p = tag_ready(tag, price / 2)
                group = strata.setdefault(f"{sign}/{h}/{price}", [0, 0, 0.0])
                group[1 - y] += 1
                group[2] += log(p if y else 1 - p)
                counts.setdefault((price, tag), [0, 0])[1 - y] += 1
            if len(row) == 9 and holder in participants:
                assert kind == 0 and participants[0] == 0 and participants[1] in (4, 6)
                if holder != 0:
                    assert sum(paid) - sum(before) == 2
                    pending[holder] = (row[-1], paid[1])
                    total += 1
                holder = sum(participants) - holder
        assert holder == 0
        lost += len(pending)
    assert total == 3893 and total - lost == sum(sum(x) for x in counts.values())
    gain = 0.0
    for (price, tag), (y, n) in counts.items():
        p, base = [tag_ready(t, price / 2) for t in (tag, 4)]
        gain += y * log(p / base) + n * log((1 - p) / (1 - base))
    fitted = sum(
        lik - sum(a * log(a / (y + n)) for a in (y, n) if a)
        for y, n, lik in strata.values()
    )
    return dict(
        sha256=carrier.PIN,
        refunds=total,
        lost=lost,
        tail=tail,
        price2_tag_ready_wait=[[q, t, *counts[q, t]] for q, t in sorted(counts)],
        strata=strata,
        log_gain=gain,
        log_gain_vs_fitted=fitted,
    )


def run():
    if not __debug__:
        raise RuntimeError("Use assertions")
    data = {}
    for sign in (1, -1):
        for via in (4, 6):
            series = [visit(sign, via, ray) for ray in (0, 4)]
            np.testing.assert_allclose(
                series[0]["tags"], series[1]["tags"], atol=1e-12, rtol=0
            )
            data[f"{sign}/{via}"] = series
    return dict(branches=data, guided=following(), free=unrestricted())


if __name__ == "__main__":
    data = run()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(data, indent=1) + "\n")
    assert same(data, json.loads(RECEIPT.read_text()))
    print(data["guided"])
