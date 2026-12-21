"""Two independent sets of instruments read the travelling load. See MOBILE.md."""

from hashlib import sha256
from math import exp, log, log1p, pi
from pathlib import Path
import gzip
import json
import sys

import numpy as np

from ... import candidate as duet
from ...receipts import same
from .. import cut

RECEIPT = Path(__file__).with_suffix(".json")
ARCHIVE = RECEIPT.with_suffix(".json.gz")
KINDS = ("load", "face", "reserve")
RUNS = (("D", 21122027), ("T", 21122028), ("D_loss", 21122029))
LIMIT = 250_000
BOUND = log(1000)


def increment(q2, ready):
    d = exp((duet.GAMMA - q2 / 2) * duet.BETA)
    t = exp((1 - q2 / 2) * duet.BETA)
    return log(d / t) if ready else log1p(-d) - log1p(-t)


def opening(graph, setting):
    loads = np.ones(20, int)
    loads[0] = 2
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[0] = np.eye(5)[0 if setting == "T" else 3]
    return law


def draw(graph, setting, seed):
    """Keep every offer, its ready mask and any native work and phase answers."""
    rng = np.random.default_rng(seed)
    law = opening(graph, setting)
    records = []
    scores = [0.0, 0.0]
    holder = 0
    for _ in range(LIMIT):
        event = duet.proposal(rng, law)
        actors = law.actors(event)
        record, reports = law.compare(event, rng)
        mask = sum((r["answer"] == "ready") << i for i, r in enumerate(reports[: len(actors)]))
        records.append(
            [
                KINDS.index(event.kind),
                event.index,
                event.choice,
                mask,
                *[r["answer"] for r in reports[len(actors) :]],
            ]
        )
        if holder in actors:
            axis = actors.index(holder)
            assert record["before"]["load"][axis] == 2
            side = holder % 2
            if holder and abs(scores[side]) < BOUND:
                scores[side] += increment(record["before"]["reserve2"][axis], mask & (1 << axis))
            if record["after"]["load"][axis] != 2:
                holder = actors[1 - axis]
                assert law.load[holder] == 2
                if setting == "D_loss":
                    # Deliberately altered control. Preserve all ledger entries.
                    law.hands[holder] = np.eye(5)[0]
        if min(map(abs, scores)) >= BOUND:
            break
    print(setting, len(records), scores, flush=True)
    return records


def simulate():
    graph = duet.graph()
    return {setting: draw(graph, setting, seed) for setting, seed in RUNS}


def encode(rows):
    return json.dumps(rows, separators=(",", ":"), allow_nan=False).encode()


def panel():
    return dict(
        questions=0,
        ready=0,
        price2_range=[10**6, 0],
        log_ratio=0.0,
        verdict="undecided",
        last_local_record=None,
    )


def read(graph, rows):
    """Reconstruct holders, prices and local clocks without using quantum amplitudes."""
    law = opening(graph, "D")
    panels = [panel(), panel()]
    clock = [0] * 20
    holder = 0
    visited = {holder}
    moves = 0
    first = None
    assert 0 < len(rows) <= LIMIT
    for kind, index, choice, mask, *extras in rows:
        assert any(p["verdict"] == "undecided" for p in panels)
        assert 0 <= kind < 3 and 0 <= index < (12 if kind == 1 else 30)
        op = duet.Opportunity(KINDS[kind], index, choice)
        actors = law.actors(op)
        assert 0 <= mask < 1 << len(actors) and 0 <= choice < len(actors)
        for i, h in enumerate(actors):
            ready = (mask >> i) & 1
            clock[h] += ready
            if h != holder or not h:
                continue
            assert law.load[h] == 2
            p = panels[h % 2]
            if p["verdict"] != "undecided":
                continue
            q = int(law.reserve2[h])
            p["questions"] += 1
            p["ready"] += ready
            lo, hi = p["price2_range"]
            p["price2_range"] = [min(q, lo), max(q, hi)]
            p["log_ratio"] += increment(q, ready)
            p["last_local_record"] = [h, clock[h], moves]
            if abs(p["log_ratio"]) >= BOUND:
                p["verdict"] = "D" if p["log_ratio"] > 0 else "T"
        if mask == (1 << len(actors)) - 1:
            event = law.apply(op)
            if law.load[holder] != 2:
                assert event["outcome"] == "odd" and holder in actors
                target = actors[1 - actors.index(holder)]
                assert law.load[target] == 2 and law.load[holder] == 1
                assert len(extras) == 2 and extras[0] in duet.LEVELS and extras[1] in range(5)
                moves += 1
                first = first or [holder, clock[holder], target, clock[target]]
                visited.add(target)
                holder = target
                continue
        assert not extras
    assert len(rows) == LIMIT or all(p["verdict"] != "undecided" for p in panels)
    return dict(
        offers=len(rows),
        first=first,
        moves=moves,
        distinct_homes=len(visited),
        even=panels[0],
        odd=panels[1],
    )


def transfer_checks(graph):
    """Both directions, both signs, every basis vector and every material edge."""
    mesh, _, _ = graph
    tested = 0
    for port in np.unique(mesh.port):
        for sign in (-1, 1):
            turn = duet.pulse(port, sign * pi / 6)
            np.testing.assert_allclose(turn @ duet.DOUBLET, duet.DOUBLET @ turn, atol=1e-13, rtol=0)
    for a, b in mesh.pair.tolist():
        for sender, target in ((a, b), (b, a)):
            for sign in (-1, 1):
                loads = np.ones(20, int)
                loads[sender] += sign
                for k, ray in enumerate(np.eye(5)):
                    law = duet.ExponentialRepair(loads, *graph)
                    law.hands[sender] = ray
                    cut.move(law, sender, target)
                    assert law.load[target] == 1 + sign
                    assert abs(sum(abs(law.hands[target, 3:]) ** 2) - (k >= 3)) < 1e-12
                    tested += 1
    return tested


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = duet.graph()
    raw = gzip.decompress(ARCHIVE.read_bytes())
    rows = json.loads(raw)
    assert list(rows) == [setting for setting, _ in RUNS]
    budget = cut.verify()["funded_limits"]["balanced"]
    assert budget["spare_lower"] >= budget["one_step_upper"]
    assert 20 * (duet.INITIAL2 - duet.MINIMUM2) // 2 == 320
    assert abs(duet.GAMMA - (3 + 5**0.5) / 2) < 1e-13 and duet.BETA == 1 / 16
    # At most the initial surplus plus the released load cost is portable.
    assert min(duet.OFFER_WEIGHTS) > 0
    affinity = 0.0
    law = opening(graph, "D")
    for q in range(duet.MINIMUM2, duet.MINIMUM2 + 2 * (320 + 20) + 1):
        law.reserve2[0] = q
        ready, _ = law.readiness_amplitudes(law.store_levels(0))
        np.testing.assert_allclose(ready, np.exp((duet.SCORES - q / 2) * duet.BETA), atol=1e-14, rtol=0)
        t, d = ready[1], ready[3]
        assert 0 < t < d < 1
        affinity = max(affinity, (t * d) ** 0.5 + ((1 - t) * (1 - d)) ** 0.5)
    assert affinity < 1
    return dict(
        archive_sha256=sha256(raw).hexdigest(),
        basis_moves=transfer_checks(graph),
        funding=budget,
        worst_affinity=float(affinity),
        per_panel_wrong_bound=0.001,
        runs={key: read(graph, rows[key]) for key, _ in RUNS},
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Mobile panel reading changed")
    return result


if __name__ == "__main__":
    if "--replay" in sys.argv:
        assert encode(simulate()) == gzip.decompress(ARCHIVE.read_bytes())
    print(json.dumps(verify(), indent=2))
