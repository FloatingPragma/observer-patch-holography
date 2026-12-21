"""Predict all holder answers on the archived free double, with four phase rules."""

import gzip
from hashlib import sha256
import heapq
import json
from math import pi
from pathlib import Path
import sys

import numpy as np

from .. import candidate as duet
from ..receipts import same
from .row_04 import mobile

RECEIPT = Path(__file__).with_suffix(".json")
MODELS = ("native", "disabled", "reversed", "dephased")


def check(a, b):
    np.testing.assert_allclose(a, b, atol=1e-11, rtol=0)


def opportunities(rows):
    return [duet.Opportunity(mobile.KINDS[k], i, c) for k, i, c, *_ in rows]


def alternate_order(ledger, rows):
    """A reverse-priority topological order of exactly the same local records."""
    last = {}
    parents = []
    children = [[] for _ in rows]
    for i, op in enumerate(opportunities(rows)):
        actors = ledger.actors(op)
        previous = {last[h] for h in actors if h in last}
        parents.append(len(previous))
        for p in previous:
            children[p].append(i)
        last.update({h: i for h in actors})
    queue = [-i for i, count in enumerate(parents) if count == 0]
    heapq.heapify(queue)
    order = []
    while queue:
        i = -heapq.heappop(queue)
        order.append(i)
        for j in children[i]:
            parents[j] -= 1
            if parents[j] == 0:
                heapq.heappush(queue, -j)
    assert len(order) == len(rows) and order != list(range(len(rows)))
    return order


def densities(ray):
    return np.tile(np.outer(ray, ray.conj()), (len(MODELS), 1, 1))


def score_update(rho, law, holder, bit):
    """Evaluate the current answer, then condition all four running predictions."""
    probabilities, (ready, wait) = law.readiness_amplitudes(law.store_levels(holder))
    forecasts = rho.diagonal(axis1=1, axis2=2).real @ probabilities
    weights = forecasts if bit else 1 - forecasts
    assert min(forecasts) > 0 and max(forecasts) < 1
    filters = np.tile(ready if bit else wait, (len(MODELS), 1)).astype(complex)
    if bit:
        filters[1, :3] = np.sqrt(probabilities[:3])
        filters[2, :3] = ready[:3].conj()
    conditioned = (
        rho * filters[:, :, None] * filters[:, None, :].conj() / weights[:, None, None]
    )
    if bit:
        # Nonselective, score-resolving projection on a successful question.
        # It preserves the degenerate score-one plane and the doublet block.
        allowed = duet.GROUP[:, None] == duet.GROUP[None, :]
        conditioned[3] *= allowed
    check(np.trace(conditioned, axis1=1, axis2=2), 1)
    return conditioned, forecasts, weights


def replay(graph, setting, rows, order=None, audit=False):
    ledger = mobile.opening(graph, setting)
    native = mobile.opening(graph, setting) if audit else None
    holder = 0
    rho = densities(ledger.hands[0])
    scores = np.zeros((2, len(MODELS)))  # wait, ready
    info = np.zeros(len(MODELS))
    variation = np.zeros(len(MODELS))
    max_difference = np.zeros(len(MODELS))
    sum_difference = np.zeros(len(MODELS))
    counts = np.zeros(2, int)
    by_kind = {k: [0, 0] for k in mobile.KINDS}
    moves = 0
    clock = [0] * 20
    tape = []
    events = opportunities(rows)
    for i in range(len(rows)) if order is None else order:
        _, _, _, mask, *tags = rows[i]
        op = events[i]
        actors = ledger.actors(op)
        bits = [(mask >> j) & 1 for j in range(len(actors))]
        if native is not None:
            keys = [("wait", "ready")[b] for b in bits] + tags
            _, reports = native.compare(
                op, recorded_choices=[dict(answer=k) for k in keys]
            )
        if holder in actors:
            axis = actors.index(holder)
            bit = bits[axis]
            rho, forecasts, weights = score_update(rho, ledger, holder, bit)
            if native is not None:
                check(forecasts[0], reports[axis]["probabilities"][0])
            yes = np.log(forecasts[0] / forecasts)
            no = np.log((1 - forecasts[0]) / (1 - forecasts))
            info += forecasts[0] * yes + (1 - forecasts[0]) * no
            variation += forecasts[0] * (1 - forecasts[0]) * (yes - no) ** 2
            difference = abs(forecasts[0] - forecasts)
            max_difference = np.maximum(max_difference, difference)
            sum_difference += difference
            scores[bit] += np.log(weights)
            counts[bit] += 1
            by_kind[op.kind][bit] += 1
            tape.append(
                [
                    holder,
                    clock[holder] + bit,
                    int(ledger.reserve2[holder]),
                    op.kind,
                    op.index,
                    op.choice,
                    bit,
                ]
            )
        for home, bit in zip(actors, bits, strict=True):
            clock[home] += bit
        if all(bits):
            record = ledger.apply(op)
            if (
                holder in actors
                and op.kind == "load"
                and record["outcome"] != "insufficient_reserve"
            ):
                port = int(ledger.mesh.port[op.index])
                angle = (2 * op.choice - 1) * pi / 6
                turn = duet.pulse(port, angle if actors[0] == holder else -angle)
                rho = turn @ rho @ turn.conj().T
            if ledger.load[holder] != 2:
                assert (
                    record["outcome"] == "odd" and holder in actors and len(tags) == 2
                )
                holder = actors[1 - actors.index(holder)]
                assert ledger.load[holder] == 2
                moves += 1
                if setting == "D_loss":
                    rho = densities(np.eye(5)[0])
                    if native is not None:
                        native.hands[holder] = np.eye(5)[0]
            else:
                assert not tags
        else:
            assert not tags
        if native is not None:
            check(rho[0], np.outer(native.hands[holder], native.hands[holder].conj()))
            np.testing.assert_array_equal(ledger.load, native.load)
            np.testing.assert_array_equal(ledger.reserve2, native.reserve2)
            np.testing.assert_array_equal(ledger.electric, native.electric)
    logs = scores.sum(axis=0)
    log_ratios = (scores[:, :1] - scores).T
    count = int(counts.sum())
    assert min(info) > -1e-9
    result = dict(
        offers=len(rows),
        moves=moves,
        questions=count,
        ready=int(counts[1]),
        wait=int(counts[0]),
        by_kind={k: dict(wait=v[0], ready=v[1]) for k, v in by_kind.items()},
        tape_sha256=sha256(
            json.dumps(tape, separators=(",", ":")).encode()
        ).hexdigest(),
        scores={
            name: dict(
                log_likelihood=float(logs[k]),
                native_minus=float(log_ratios[k].sum()),
                native_minus_ready=float(log_ratios[k, 1]),
                native_minus_wait=float(log_ratios[k, 0]),
                conditional_information=float(info[k]),
                fluctuation_scale=float(np.sqrt(variation[k])),
                mean_probability_difference=float(sum_difference[k] / count),
                max_probability_difference=float(max_difference[k]),
            )
            for k, name in enumerate(MODELS)
        },
    )
    return result


def collect(audit=False):
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    raw = gzip.decompress(mobile.ARCHIVE.read_bytes())
    original = json.loads(mobile.RECEIPT.read_text())
    digest = sha256(raw).hexdigest()
    assert digest == original["archive_sha256"]
    data = json.loads(raw)
    graph = duet.graph()
    reports = {}
    for setting, rows in data.items():
        actual = replay(graph, setting, rows, audit=audit)
        alternate = alternate_order(mobile.opening(graph, setting), rows)
        other = replay(graph, setting, rows, order=alternate)
        assert same(actual, other)
        assert actual["moves"] == original["runs"][setting]["moves"]
        actual["alternate_reordered_events"] = sum(
            i != j for i, j in enumerate(alternate)
        )
        reports[setting] = actual
    for score in reports["D"]["scores"].values():
        check([score["native_minus"], score["max_probability_difference"]], 0)
    return dict(archive_sha256=digest, models=list(MODELS), runs=reports)


def verify(audit=False):
    result = collect(audit)
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Flight likelihood comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify("--audit" in sys.argv), indent=2))
