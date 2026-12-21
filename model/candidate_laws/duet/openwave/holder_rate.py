"""Check the moving clock on complete unsteered single-half histories."""

from hashlib import sha256
import gzip
import json
from math import exp
from pathlib import Path
import sys
import numpy as np
from scipy.stats import beta, binom, nbinom

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.row_04 import pulse
from model.candidate_laws.duet.receipts import same

RECEIPT = Path(__file__).with_suffix(".json")
ARCHIVE = Path(__file__).with_suffix(".json.gz")
DIRECTION = ARCHIVE.with_name("holder_direction.json.gz")
STARTS = (0, 13, 5, 19)
SEED = 202612212343
COUNT = 96
KAPPA = 2 * exp((law.GAMMA - 3) / 16) / 165


def run(start, seed, direction=False):
    sim = law.ExponentialRepair(np.ones(20, int), *law.graph())
    sim.reserve2[:] = law.MINIMUM2
    sim.reserve2[start] += 1
    sim.hands[:] = np.eye(5)[3]
    sim.energy2 = sim.total()
    rng = np.random.default_rng(seed)
    rows = []
    ticks = [0] * 20
    versions = [0] * 20
    bank = [set() for _ in range(20)]
    edges = sim.mesh.pair.tolist()
    neighbors = [
        sorted(j for e in edges if i in e for j in e if j != i) for i in range(20)
    ]
    paid = questions = 0
    while questions < 400 if direction else paid < COUNT:
        op = law.proposal(rng, sim)
        homes = list(sim.actors(op))
        rec, replies = sim.compare(op, rng)
        paid += int(rec["outcome"] == "transferred")
        mask = 0
        for k, (i, q) in enumerate(zip(homes, replies, strict=True)):
            assert q["home"] == i and q["kind"] == "readiness"
            bit = int(q["answer"] == "ready")
            mask |= bit << k
            versions[i] += 1
            ticks[i] += bit
            bank[i].add(len(rows))
        if op.kind == "reserve" and 7 in rec["before"]["reserve2"]:
            questions += mask >> rec["before"]["reserve2"].index(7) & 1
        rows.append(
            [
                op.kind,
                op.index,
                op.choice,
                homes,
                [versions[i] for i in homes],
                [ticks[i] for i in homes],
                mask,
                rec["before"]["reserve2"],
                rec["outcome"],
            ]
        )
    sim.check()
    sim.budget_check()
    assert np.all(sim.load == 1) and np.all(sim.electric == 0)
    assert np.allclose(sim.hands[:, :3], 0, rtol=0, atol=1e-12)
    bound = int(law.sphere._flood(neighbors)["latest_seal_version"])
    assert law.sphere._consent(sim.load, np.array(neighbors).T, bound) == 0
    for _ in range(bound):
        bank = [s.union(*(bank[j] for j in neighbors[i])) for i, s in enumerate(bank)]
    assert all(len(s) == len(rows) for s in bank)
    return rows


def generate(direction=False):
    samples = [
        run(h, SEED + i + (8 if direction else 0), direction)
        for i, h in enumerate(STARTS)
    ]
    return json.dumps(
        samples, separators=(",", ":"), default=lambda x: x.item()
    ).encode()


def count_offers(rows):
    outward = inward = 0
    for kind, _, choice, _, _, _, mask, prices, _ in rows:
        if kind == "reserve" and 7 in prices:
            k = prices.index(7)
            if mask >> k & 1:
                if choice == k:
                    outward += 1
                else:
                    inward += 1
    return outward, inward


def read(start, rows, direction=False):
    # Match local clocks at the two ends of each payment.
    tapes = [[] for _ in range(20)]
    moves = []
    for kind, index, choice, homes, versions, ticks, mask, prices, outcome in rows:
        assert len(homes) == len(ticks) == len(prices) == len(versions)
        assert 0 <= mask < 2 ** len(homes) and 0 <= choice < len(homes)
        ready = mask + 1 == 2 ** len(homes)
        assert (outcome == "waiting") == (not ready)
        assert (outcome == "transferred") == (
            ready and kind == "reserve" and prices[choice] == 7
        )
        for k, h in enumerate(homes):
            tapes[h].append(
                (
                    versions[k],
                    ticks[k],
                    mask >> k & 1,
                    prices[k],
                    outcome == "transferred",
                )
            )
        if outcome == "transferred":
            assert (
                kind == "reserve"
                and mask == 3
                and prices[choice] == 7
                and prices[1 - choice] == 6
            )
            moves.append(
                (homes[choice], ticks[choice], homes[1 - choice], ticks[1 - choice])
            )
    accumulated = 0
    for home, tape in enumerate(tapes):
        price = 6 + int(home == start)
        t = 0
        for n, (v, tick, bit, incoming, paid) in enumerate(sorted(tape), 1):
            t += bit
            accumulated += bit * (price == 7)
            assert (v, tick, incoming) == (n, t, price)
            if paid:
                price = 13 - price
    out, inc = count_offers(rows)
    paid = len(moves)
    assert out + inc == 400 if direction else paid == COUNT
    location = start
    received = total = 0
    while moves:
        move = min((m for m in moves if m[0] == location), key=lambda m: m[1])
        moves.remove(move)
        _, depart, location, arrival = move
        assert depart > received
        total += depart - received
        received = arrival
    total += max(t[1] for t in tapes[location]) - received
    assert accumulated == total
    return dict(
        start=start,
        end=location,
        ticks=total,
        comparisons=len(rows),
        out=out,
        inward=inc,
        moves=paid,
        waits=sum(r[-1] == "waiting" for r in rows),
    )


def timing(moves, ticks, kappa):
    # Each holder tick independently gives a payment with chance 3*kappa.
    fail = ticks - moves
    expected = moves / (3 * kappa)
    return dict(
        ticks=ticks,
        moves=moves,
        mean_prediction=expected,
        estimated_rate=moves / ticks / 3,
        lower=float(nbinom.cdf(fail, moves, 3 * kappa)),
        upper=float(nbinom.sf(fail - 1, moves, 3 * kappa)),
        interval=[
            float(beta.ppf(0.025, moves, fail + 1) / 3),
            float(beta.ppf(0.975, moves, fail) / 3) if fail else 1 / 3,
        ],
    )


def lag(report, out, inward):
    H = 55 / 4
    p = KAPPA * 165 / 2
    t, m = report["ticks"], report["moves"]
    parts = [t - H * (out + inward), H * (inward - out), 2 * H * (out - m / p)]
    assert abs(sum(parts) - t + report["mean_prediction"]) < 1e-8
    return dict(
        out=out,
        inward=inward,
        spacing_direction_receiver=parts,
        inward_upper=float(nbinom.sf(inward - 1, out, 0.5)),
        spacing_upper=float(nbinom.sf(t - out - inward - 1, out + inward, 1 / H)),
    )


def collect():
    reports, delivery = pulse.delivered()
    assert delivery["recipients"] == 20
    stays, _ = pulse.itinerary(reports[::-1])
    old = [b - a for visits in stays.values() for a, b, _ in visits]
    empty = [
        q
        for moved, _, prices, _, answers in reports
        if not moved
        for price, q in zip(prices, answers, strict=True)
        if price == 6
    ]
    raw = gzip.decompress(ARCHIVE.read_bytes())
    panel = [
        read(h, rows[::-1]) for h, rows in zip(STARTS, json.loads(raw), strict=True)
    ]
    count = len(STARTS) * COUNT
    total = sum(i["ticks"] for i in panel)
    prior = timing(len(old), sum(old), KAPPA)
    journal = json.loads(gzip.decompress(pulse.ARCHIVE.read_bytes()))["actual"][
        "journal"
    ]
    old_out, old_in = count_offers(
        [
            (
                r["kind"],
                None,
                r["choice"],
                None,
                None,
                None,
                sum((q["answer"] == "ready") << k for k, q in enumerate(r["quantum"])),
                r["before"]["reserve2"],
                None,
            )
            for r in journal
        ]
    )
    new = timing(count, total, KAPPA)

    def counts(group):
        return (sum(i[k] for i in group) for k in ("out", "inward"))

    out, inc = counts(panel)
    predicted = (old_out + out) / (old_out + old_in + out + inc)
    follow = gzip.decompress(DIRECTION.read_bytes())
    trials = [
        read(h, rows[::-1], True)
        for h, rows in zip(STARTS, json.loads(follow), strict=True)
    ]
    o, b = counts(trials)
    fixed = dict(
        seed=SEED + 8,
        archive=sha256(follow).hexdigest(),
        panel=trials,
        out=o,
        inward=b,
        ticks=sum(i["ticks"] for i in trials),
        moves=sum(i["moves"] for i in trials),
        fair_left=float(binom.cdf(o, o + b, 0.5)),
        prior_fit=predicted,
        fit_right=float(binom.sf(o - 1, o + b, predicted)),
    )
    return dict(
        seed=SEED,
        archive=sha256(raw).hexdigest(),
        model=KAPPA,
        panel=panel,
        empty=[sum(empty), len(empty)],
        old=prior,
        new=new,
        old_lag=lag(prior, old_out, old_in),
        new_lag=lag(new, out, inc),
        fixed=fixed,
        slow_forecast=timing(count, total, prior["estimated_rate"]),
    )


def verify(replay=False):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    if replay:
        assert generate() == gzip.decompress(ARCHIVE.read_bytes())
        assert generate(True) == gzip.decompress(DIRECTION.read_bytes())
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Holder clock results changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify("--replay" in sys.argv), indent=2))
