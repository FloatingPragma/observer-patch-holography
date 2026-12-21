"""A reading at cancellation predicts the sum of face receipts outside its past."""

from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ...receipts import same
from .. import pair_energy
from . import read, journal, launch

OUT = Path(__file__).with_suffix(".json")
EDGES = read.GRAPH.mesh.pair.tolist()
ROOT = 0
FAR = 13
FLOOR = 5
MAXIMUM = 172 - 20 * 3


@cache
def members(kind, k):
    return read.GRAPH.actors(law.Opportunity(launch.KINDS[kind], k, 0))


def classify(events, t):
    # Carry sets of *release* ancestors through every local question,
    # and one bit for descent from the unique cancellation.
    prior = [frozenset() for _ in range(20)]
    later = [False] * 20
    clocks = [0] * 20
    holders = {t: ROOT, -t: FAR}
    a_moves = partner_bill = 0
    payments = []
    meeting = None
    for kind, k, mask, *info in events:
        homes = members(kind, k)
        for j, h in enumerate(homes):
            clocks[h] += (mask >> j) & 1
        past = frozenset().union(*(prior[h] for h in homes))
        seen = any(later[h] for h in homes)
        if info:
            assert mask == (1 << len(homes)) - 1
            if kind == 1:
                payee, w = info
                h = homes[payee]
                payments.append((k, h, clocks[h], w, seen))
                past = past | {len(payments) - 1}
            elif info == [0]:
                assert (
                    kind == 0
                    and meeting is None
                    and set(homes) == set(holders.values())
                )
                ancestors = past
                meeting = holders[-t]
                seen = True
            else:
                s, slot, w = info
                assert kind == 0 and meeting is None and holders[s] == homes[slot]
                holders[s] = homes[1 - slot]
                if s == t:
                    a_moves += 1
                else:
                    partner_bill += w
        for h in homes:
            prior[h] = past
            later[h] = seen
    assert meeting is not None
    totals = dict(past=0, unordered=0, future=0)
    receipts = []
    for i, (k, h, tick, w, seen) in enumerate(payments):
        assert not (seen and i in ancestors)
        group = "past" if i in ancestors else ("future" if seen else "unordered")
        totals[group] += w
        receipts.append([group, h, tick, k, w])
    return meeting, a_moves, partner_bill, totals, receipts


def reference(rows):
    """Keep only clock replies, wait prices, settings and movements."""
    v = (np.eye(5)[0] + np.eye(5)[3]).astype(complex)
    home = ROOT
    for kind, k, bit, ready, result, swap, price, _ in rows:
        homes = members(kind, k)
        j = homes.index(home)
        # A ready reply contributes no price dependence after normalization.
        v *= read.meter(17 if ready else price, ready)
        v /= np.linalg.norm(v)
        if launch.OUT[result] in ("odd", "strict"):
            v = read.turn(int(read.GRAPH.mesh.port[k]), (2 * bit - 1) * (1 - 2 * j)) @ v
        if swap:
            home = homes[1 - j]
    return (
        home,
        -2 * read.ETA * np.conj((1j if home % 2 else 1) * v[0]) * v[3],
        abs(v[0]) ** 2 + abs(v[3]) ** 2,
    )


def predict(t, c, detector, m, bill, past, theta, draws, pair):
    # Neither the actual credits outside the past nor the signed contacts
    # enter this inversion. There is a fixed finite list before detection.
    p = np.array(detector).sum(axis=1)
    y = p[:, 0] - p[:, 3]
    base = m + 1 + bill - past
    energy = np.arange(FLOOR, MAXIMUM + 1)
    energy = energy[(energy - base) % 2 == 0]
    index = t * (energy - base) // 2
    expected = (read.PHASE[None, :] * c * np.exp(1j * theta * index[:, None])).real
    errors = abs(expected - y).max(axis=1)
    win = int(errors.argmin())
    assert errors[win] < 1.0e-11
    # Half the minimum contrast separation is the inevitable error
    # threshold at which two ideal tables can first have a common reading.
    gap = np.max(abs(expected - expected[win]), axis=1)
    tolerance = float(np.partition(gap, 1)[1] / 2)
    assert tolerance > errors[win]
    freq = [(arm.count(0) - arm.count(3)) / len(arm) for arm in draws]
    closest = int(abs(expected - freq).max(axis=1).argmin())
    counts = np.array([[arm.count(tag) for arm in draws] for tag in (0, 3)])
    logp = (
        np.log((pair + expected) / 2) @ counts[0]
        + np.log((pair - expected) / 2) @ counts[1]
    )
    # A tie is not a resolution.
    unique = logp[win] > np.delete(logp, win).max() + 1e-10
    return dict(
        predicted=int(energy[win]) - FLOOR,
        index=int(index[win]),
        zero_phase=base - FLOOR,
        sample_max_error_hit=closest == win,
        sample_likelihood_hit=bool(unique),
        tolerance=tolerance,
    )


def locate(labels, t):
    def trace(h):
        candidates = []
        for x, (a, b) in zip(labels, EDGES, strict=True):
            if (a == h and x == -t) or (b == h and x == t):
                candidates.append(a + b - h)
        return candidates

    (first,) = trace(ROOT)
    (second,) = trace(first)
    # Find all shortest completions with this prefix, using only the
    # unlabelled graph for the three remaining steps.
    paths = [[ROOT, first, second]]
    for _ in range(3):
        paths = [
            p + [a + b - p[-1]]
            for p in paths
            for a, b in EDGES
            if p[-1] in (a, b) and a + b - p[-1] not in p
        ]
    (expected,) = [p for p in paths if p[-1] == FAR]
    test = [0] * 30
    for a, b in zip(expected, expected[1:]):
        test[EDGES.index(sorted([a, b]))] = t * (1 if b < a else -1)
    assert labels == test
    return "-".join(map(str, expected))


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    raw = gzip.decompress(journal.ARCHIVE.read_bytes())
    inputs = gzip.decompress(launch.ARCHIVE.read_bytes())
    edges = journal.EDGES.read_bytes()
    theta = json.loads(read.work_phase.RECEIPT.read_text())["unit_angle"]
    pair_cost = pair_energy.verify()["pair_release"]
    assert pair_cost == 2
    records = []
    forecasts = []
    paths = Counter()
    for case, events, labels in zip(
        json.loads(inputs), json.loads(raw), json.loads(edges), strict=True
    ):
        t, coin, rows, (_, tag), _, detector, draws = case
        meet, m, bill, amounts, receipts = classify(events, t)
        site, c, pair = reference(rows)
        assert site == meet and m == sum(r[5] for r in rows) - 1
        estimate = predict(t, c, detector, m, bill, amounts["past"], theta, draws, pair)
        # A second reader receives actual endpoint prices and non-swap
        # changes on this release. It receives neither m nor detector data.
        other = sum(r[7] - r[6] for r in rows if not r[5])
        # Strict consumes two units of load cost in addition to its seam bill.
        net = rows[0][6] - rows[-1][7] + other + bill - amounts["past"] - FLOOR
        measured = net + int(pair_cost)
        assert amounts["unordered"] + amounts["future"] - net == pair_cost
        assert measured == estimate["predicted"]
        assert estimate["predicted"] == amounts["unordered"] + amounts["future"]
        assert estimate["index"] == read.follow(t, rows)["I"]
        # Reverse direction. Withhold all phase data and reconstruct I
        # from the total credit, the number of moves and partner bills.
        index = t * (FLOOR + sum(amounts.values()) - m - 1 - bill) / 2
        assert index == estimate["index"]
        forecasts.append(
            dict(
                t=t,
                coin=coin,
                tag=tag,
                draws=draws,
                c=c,
                pair=pair,
                moves=m,
                I=index,
                outside=amounts["future"] + amounts["unordered"],
            )
        )
        paths[locate(labels, t)] += 1
        records.append(
            dict(
                site=site,
                start=rows[0][6],
                end=rows[-1][7],
                B=other,
                from_labels=measured,
                moves=m,
                other_work=bill,
                **estimate,
                **amounts,
                receipts=receipts,
            )
        )
    assert len(records) == launch.N
    totals = {g: sum(a[g] for a in records) for g in ("past", "unordered", "future")}
    counts = {g: sum(a[g] > 0 for a in records) for g in (*totals, "predicted")}
    thresholds = {
        str(x): sum(a["tolerance"] > x for a in records) for x in (0.01, 0.001, 0.0001)
    }
    ids = examples(records)
    return dict(
        sha256=sha256(raw).hexdigest(),
        launch=sha256(inputs).hexdigest(),
        edges=sha256(edges).hexdigest(),
        reported=len(records),
        pair_cost=pair_cost,
        label_hits=sum(
            a["from_labels"] == a["unordered"] + a["future"] for a in records
        ),
        sample_hits={
            k: sum(a[k] for a in records)
            for k in ("sample_max_error_hit", "sample_likelihood_hit")
        },
        half_index=sum(a["predicted"] % 2 for a in records),
        paths=dict(paths),
        totals=totals,
        positive=counts,
        resolved=thresholds,
        zero_missed=sum(a["zero_phase"] != a["predicted"] for a in records),
        largest=max(a["predicted"] for a in records),
        weakest=min(a["tolerance"] for a in records),
        free=read.scores(forecasts, theta, False),
        conditional=read.scores(forecasts, theta, True),
        examples={str(i): a for i, a in enumerate(records) if i in ids},
    )


def examples(records):
    return {
        max(range(len(records)), key=lambda i: records[i][key])
        for key in ("future", "unordered", "predicted", "tolerance")
    }


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Balance predictions changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
