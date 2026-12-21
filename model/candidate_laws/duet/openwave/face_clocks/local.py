"""The first entry at 1 after a marked meeting, allowing unseen excursions."""

from copy import deepcopy
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import binomtest

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.face_clocks import sample, settle
from model.candidate_laws.duet.openwave.second_visit import visit
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
SEED = 202612220225


def forecast(arm, sign):
    v = visit.Reading(**json.loads(visit.OUT.read_text())["calibration"]["readings"])
    k = 5 if arm == "near" else 3
    u = visit.conjugate(visit.turn(sign))
    r, w, d = visit.filters(v, 0)
    x = (r + w) @ u @ visit.GROUND
    # Union of questions at 1 or 6. Each has weight 165, sharing only face 5.
    a = 13 * d
    live = (140 * (r + w) + a * (u.conj().T @ r - (k + 1) * r)) / 305
    y = visit.inverse(live) @ x
    hit = float((25 / 305 * visit.TRACE @ y).real)
    refund = float((a / 305 * visit.TRACE @ r @ y).real)
    visit.check(165 / 25 * hit + k * refund, 1)
    # After refund the required setting competes with every contact at 1.
    # Even a successful relaunch is useless unless the next 1 contact is F.
    extra = 13 / 178 * 25 / 165
    low = 25 / (165 + k * a * v.p1)
    high = 25 / (165 + k * a * v.p0)
    # P(early refund) = (1 - 165*hit/25) / k; the upper bound
    # on a local report is increasing in hit.
    coarse = [low, high + (1 - 165 * high / 25) * extra / k]
    upper = hit + extra * refund
    assert coarse[0] < hit < upper < coarse[1]
    return dict(no_departure=hit, refund=refund, upper=upper, coarse=coarse)


class Prefix:
    """Replay retained readiness only, sampling any further work and tag choices."""

    def __init__(self, yes, rng):
        self.bits = list(map(int, ~yes))
        self.rng = rng

    def choice(self, size, p):
        if self.bits:
            i = self.bits.pop(0)
            assert p[i] > 0
            return i
        return self.rng.choice(size, p=p)


def branch(arm, sign, rng):
    sim = settle.opening(sign, 16 if arm == "near" else 12)[0]
    while True:
        op = law.proposal(rng, sim)
        if {0, 6}.intersection(sim.actors(op)):
            trial = deepcopy(sim)
            rec, _ = trial.compare(op, rng)
            if rec["outcome"] != "waiting":
                break
            sim = trial
        else:
            sim.compare(op, rng)
    # The identity of that first approval is independent of the preceding
    # failed attempts on the sharp opening. The three work labels give
    # identical rays after conditioning on tag 4.
    op = event(sim, (0, 6), int(sign < 0))
    sim.compare(op, Branch((0, 0, 0, 4)))
    return sim


def complete(arm, sign, trail, row, future, rng):
    sim = branch(arm, sign, rng)
    for index, (ops, active, k, yes, pr) in enumerate(trail):
        i = np.searchsorted(active, row)
        assert active[i] == row
        actors = {6} if not index else set(sample.HOMES)
        # Reinsert each omitted run conditional on its first retained event.
        while True:
            op = law.proposal(rng, sim)
            if actors.intersection(sim.actors(op)):
                break
            sim.compare(op, rng)
        op = ops[k[i]]
        sites = sim.actors(op)
        if index:
            assert 1 not in sites
        mask = Prefix(yes[i, : len(sites)], rng)
        rec, logs = sim.compare(op, mask)
        assert not mask.bits
        np.testing.assert_allclose(
            [x["probabilities"][0] for x in logs[: len(sites)]],
            pr[i, : len(sites)],
            atol=2e-12,
            rtol=0,
        )
    assert rec["outcome"] == "odd" and sim.load[0] == 1 + sign and sim.load[6] == 1
    for op in future:
        sites = sim.actors(op)
        rec, replies = sim.compare(op, rng)
        if 1 in sites:
            assert sites == sample.HOMES
            hit = rec["before"]["load"][sites.index(6)] == 1 + sign
            return hit, replies[sites.index(1)]["answer"] == "ready"
        if rec["outcome"] == "strict":
            return False, False
    raise AssertionError("No next entry at 1")


def replay(arm, sign):
    seed = [SEED, int(arm == "far"), int(sign < 0)]
    rng = np.random.default_rng([*seed, 0])
    start = sample.opening(arm, sign)
    move = event(start, (0, 6), int(sign < 0))
    trail, refunds, possible, mimic = [], [], [], []
    marked = ready = 0
    assert all(
        (
            1 not in start.actors(op)
            or 6 not in start.actors(op)
            or start.actors(op) == sample.HOMES
        )
        for op, _ in settle.SETTINGS
    )

    def trace(ops, active, k, yes, pr, action, rows):
        nonlocal marked, ready
        trail.append((ops, active, k, yes, pr))
        if len(trail) == 1:
            return
        # Before the loss columns are blanked, column 5 is Q1.
        seen = (action == sample.MARK) & (rows[active, 5] == 0)
        marked += int(seen.sum())
        ready += int(yes[seen, sample.HOMES.index(1)].sum())
        for i in np.flatnonzero((action == 0) & (rows[active, 5] == 0)):
            row = int(active[i])
            refunds.append(row)
            future = []
            while True:
                op = law.proposal(rng, start)
                future.append(op)
                if 1 in start.actors(op):
                    break
            if start.actors(op) == sample.HOMES and move in future:
                possible.append(row)
                extra_rng = np.random.default_rng([*seed, 1, row])
                hit, tick = complete(arm, sign, trail, row, future, extra_rng)
                if hit:
                    mimic.append(row)
                    ready += int(tick)

    rows = sample.panel(arm, sign, trace=trace)
    q1 = sample.COLUMNS.index("Q1")
    original = sum(r[-1] for r in rows if r[2] == "F" and r[q1] == 0)
    assert marked == original
    n = original + len(mimic)
    return rows, dict(
        no_departure=original,
        refund=len(refunds),
        possible=possible,
        mimic=mimic,
        local=n,
        ready=ready,
        fraction=n / sample.N,
        interval=list(map(float, binomtest(n, sample.N).proportion_ci(1 - 0.01 / 4))),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    all_rows = []
    data = {}
    for arm in ("near", "far"):
        records = {}
        total = 0
        for s in (1, -1):
            rows, report = replay(arm, s)
            all_rows.extend(rows)
            total += report["local"]
            records[str(s)] = dict(calculated=forecast(arm, s), observed=report)
        n = 2 * sample.N
        ticks = sum(r["observed"]["ready"] for r in records.values())
        d = json.loads(visit.OUT.read_text())["calibration"]["readings"]["upper"]
        band = np.mean([r["observed"]["interval"] for r in records.values()], axis=0)
        data[arm] = dict(
            signs=records,
            total=total,
            ready=ticks,
            null_p=float(binomtest(ticks, total, d).pvalue),
            per_start=total / n,
            interval=list(map(float, band)),
        )
    assert same(sample.summarize(all_rows), json.loads(sample.OUT.read_text()))
    assert data["near"]["interval"][1] < data["far"]["interval"][0]
    return dict(seed=SEED, per_sign=sample.N, **data)


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        data = collect()
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    else:
        data = verify()
    for arm in ("near", "far"):
        print(arm, data[arm]["total"], data[arm]["interval"])
