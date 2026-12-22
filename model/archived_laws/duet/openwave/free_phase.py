"""Score all receiving-single phase answers from two previously stopped releases."""

from functools import lru_cache
import gzip
from hashlib import sha256
import json
from math import pi
from pathlib import Path
import sys

import numpy as np

from .. import candidate as duet
from ..receipts import same
from . import work_phase
from .row_04 import mobile

RECEIPT = Path(__file__).with_suffix(".json")
ALTERNATIVES = ("deleted", "reversed", "erased")
COLUMNS = [
    "sender",
    "tick",
    "target",
    "tick_at_target",
    "port",
    "choice",
    "paid",
    "edge",
    "work_tag",
    "phase",
    "p0",
    "p1",
    "p2",
    "p3",
    "p4",
    "p0_deleted",
    "p0_reversed",
]


@lru_cache(None)
def filters(q2):
    store = q2 / 2 - np.array([0, 1, 1, duet.GAMMA, duet.GAMMA])
    p = np.exp(-duet.BETA * store)
    return np.sqrt(1 - p), np.sqrt(p) * np.exp(1j * duet.BETA * store)


def unit(ray):
    return ray / np.linalg.norm(ray)


def forecast(ray, home, work, angle):
    """Distribution given the recorded noisy work, before seeing the phase answer."""
    weighted = unit(
        ray * np.sqrt((1 - duet.STRENGTH) / 3 + duet.STRENGTH * (duet.GROUP == work))
    )
    analyser = duet.basis(home).conj().T
    arms = np.exp(1j * angle * np.array([1, 0, -1]))
    hand = np.tile(weighted, (3, 1))
    hand[:, 3:] *= arms[:, None]
    probabilities = abs(hand @ analyser.T) ** 2
    erased = probabilities[0].copy()
    erased[[0, 3]] = erased[[0, 3]].mean()
    probabilities = np.vstack((probabilities, erased))
    # Common probabilities on the merged outcomes, including all three untouched labels.
    merged = probabilities[:, [0, 1, 2, 4]].copy()
    merged[:, 0] += probabilities[:, 3]
    assert np.max(abs(merged - merged[0])) < 1e-12
    assert np.max(abs(merged.sum(axis=1) - 1)) < 1e-12
    return probabilities


def score(rows):
    """Observed log likelihood ratio and summed conditional relative entropy, in nats."""
    observed = np.zeros(3)
    information = np.zeros(3)
    split = changed = scored_changes = 0
    for answer, p in rows:
        split += answer in (0, 3)
        if abs(p[0, 0] - p[1, 0]) > 1e-10:
            changed += 1
            scored_changes += answer in (0, 3)
        for k in (0, 3):
            if p[0, k] > 0:
                assert np.min(p[:, k]) > 0
                log_ratio = np.log(p[0, k] / p[1:, k])
                information += p[0, k] * log_ratio
                if answer == k:
                    observed += log_ratio
        assert p[0, answer] > 0
    return dict(
        moves=len(rows),
        fine_pair=split,
        changed=changed,
        scored_changes=scored_changes,
        log_vs=dict(zip(ALTERNATIVES, observed.tolist(), strict=True)),
        information=dict(zip(ALTERNATIVES, information.tolist(), strict=True)),
    )


def replay(graph, setting, rows, step, audit):
    # Rebuild only the classical ledger and the filters for singles. No double hand is needed.
    loads = np.ones(20, int)
    loads[0] = 2
    ledger = duet.LocalRepair(loads, *graph)
    singles = {h: duet.OPENING for h in range(1, 20)}
    ticks = [0] * 20
    native = mobile.opening(graph, setting) if audit else None
    traces, all_moves, live, unit_edges = [], [], [], []
    for kind, index, choice, mask, *tags in rows:
        op = duet.Opportunity(mobile.KINDS[kind], index, choice)
        homes = ledger.actors(op)
        bits = [(mask >> i) & 1 for i in range(len(homes))]
        for h, b in zip(homes, bits, strict=True):
            ticks[h] += b
            if h in singles:
                singles[h] = unit(singles[h] * filters(int(ledger.reserve2[h]))[b])
        if native is not None:
            answers = [("wait", "ready")[b] for b in bits] + tags
            _, reports = native.compare(
                op, recorded_choices=[dict(answer=a) for a in answers]
            )
        if not all(bits):
            assert not tags
            continue
        row = ledger.apply(op)
        if op.kind != "load" or row["outcome"] == "insufficient_reserve":
            assert not tags
            continue
        port = int(ledger.mesh.port[index])
        turn = duet.pulse(port, (2 * choice - 1) * pi / 6)
        for h, rotation in zip(homes, (turn, turn.conj().T), strict=True):
            if h in singles:
                singles[h] = rotation @ singles[h]
        before, after = row["before"], row["after"]
        if before["load"] == after["load"]:
            assert not tags
            continue
        assert row["outcome"] == "odd" and len(tags) == 2
        sender = homes[before["load"].index(2)]
        target = homes[after["load"].index(2)]
        debit = sum(before["reserve2"]) - sum(after["reserve2"])
        assert debit % 4 == 2
        paid = debit // 2
        oriented = (1 - paid) // 2
        p = forecast(singles.pop(target), sender, tags[0], step * oriented)
        edge = oriented if sender < target else -oriented
        assert before["electric"] == [edge]
        if native is not None:
            assert reports[-1]["home"] == sender and reports[-1]["kind"] == "phase"
            np.testing.assert_allclose(
                reports[-1]["probabilities"], p[0], rtol=0, atol=1e-10
            )
        answer = tags[1]
        all_moves.append((answer, p))
        if edge:
            live.append((answer, p))
            if abs(edge) == 1:
                unit_edges.append((answer, p))
        traces.append(
            [
                sender,
                ticks[sender],
                target,
                ticks[target],
                port,
                choice,
                paid,
                edge,
                *tags,
                *p[0].tolist(),
                float(p[1, 0]),
                float(p[2, 0]),
            ]
        )
        singles[sender] = duet.basis(sender)[:, answer]
    return dict(
        offers=len(rows),
        all=score(all_moves),
        nonzero=score(live),
        unit_edges=score(unit_edges),
        trace=traces,
    )


def collect(audit=False):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    raw = gzip.decompress(mobile.ARCHIVE.read_bytes())
    original = json.loads(mobile.RECEIPT.read_text())
    digest = sha256(raw).hexdigest()
    assert digest == original["archive_sha256"]
    books = json.loads(raw)
    graph = duet.graph()
    step = work_phase.verify()["unit_angle"]
    runs = {}
    for setting in ("D", "T"):
        run = replay(graph, setting, books[setting], step, audit)
        expected = original["runs"][setting]
        assert (
            run["offers"] == expected["offers"]
            and run["all"]["moves"] == expected["moves"]
        )
        assert run["trace"][0][:4] == expected["first"]
        runs[setting] = run
    return dict(archive_sha256=digest, step=step, columns=COLUMNS, runs=runs)


def verify(audit=False):
    result = collect(audit)
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Free phase forecasts changed")
    return result


if __name__ == "__main__":
    for key, run in verify("--audit" in sys.argv)["runs"].items():
        print(key, run["all"], run["nonzero"])
