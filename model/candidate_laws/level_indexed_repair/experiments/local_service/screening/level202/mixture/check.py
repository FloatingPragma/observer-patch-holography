"""Check integer enclosures, all donor exclusions and two simultaneous native mixtures."""

import argparse
from fractions import Fraction as F
import gzip
import json
from math import ceil
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from forecast import calibration, GATES, DOSE


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def ceiling(a, b):
    return -((-a) // b)


class Score:
    """One residual bound for one linear combination, accumulated over all visits."""

    def __init__(self, weights, columns, scale, edges, barrier, beta, hands):
        x, y = map(F, weights)
        d = x.denominator * y.denominator
        z = [int(d * x) * a + int(d * y) * b for a, b in zip(*columns)] + [0]
        self.d = d * scale * beta
        self.m = [u * beta for u in z]
        self.unknown = self.known = 0
        n = len(edges)
        interior = [i for i in range(n) if i not in GATES]
        err = max(abs(3 * z[i] - sum(z[j] for j in edges[i])) for i in interior)
        self.e = [0 if i in GATES else err * barrier[i] for i in range(n)] + [0]
        assert all(self.m[g] == t * self.d for g, t in zip(GATES, (x, y)))
        for i in interior:
            # Each site contributes either nothing, its first difference, or minus
            # its last difference. Both endpoints have certified enclosure error.
            gap = [self.m[j] - self.m[i] for j in edges[i]]
            rad = [self.e[i] + self.e[j] for j in edges[i]]
            self.unknown += max(abs(v) + e for v, e in zip(gap, rad))
            k = hands[i]
            last = (k + 2) % 3
            self.known += max(0, gap[k] + rad[k], -gap[last] + rad[last])
        assert self.known <= self.unknown

    def lo(self, i):
        return self.m[i] - self.e[i]

    def hi(self, i):
        return self.m[i] + self.e[i]

    def forecast(self, s, dose):
        return max(0, ceiling(dose * self.lo(s) - self.unknown, self.d)), min(
            dose, (dose * self.hi(s) + self.unknown) // self.d
        )


def inverse(h, z, rect, ids):
    out = {}
    for i, site in enumerate(ids):
        if i in GATES:
            continue
        lo = max(1, sum(r[0] for r in rect))
        hi = None
        for g, (lower, upper) in zip((h, z), rect):
            assert g.lo(i) > 0
            lo = max(lo, ceiling(lower * g.d - g.unknown, g.hi(i)))
            top = (upper * g.d + g.unknown) // g.lo(i)
            hi = top if hi is None else min(top, hi)
        if lo <= hi:
            out[site] = [lo, hi]
    return out


def bounds(score, weights, count, group, eligible, budget=None):
    tested = sum(x * y for x, y in zip(weights, count))
    worst = max(score.hi(i) for i in eligible if i not in group)
    group_peak = max(score.hi(i) for i in group)
    if budget is None:
        assert worst <= 0
        common = 0
        cost = group_peak
    else:
        common = budget * worst
        cost = group_peak - worst
    assert cost > 0

    def required(error):
        return max(0, ceil((tested * score.d - error - common) / cost))

    res = dict(
        weights=list(map(str, weights)),
        sites=sorted(group),
        observedScore=str(tested),
        anyHandsUpperError=str(F(score.unknown, score.d)),
        calibratedHandsUpperError=str(F(score.known, score.d)),
        minimumWithAnyHands=required(score.unknown),
        minimumWithCalibratedHands=required(score.known),
    )
    if budget is not None:
        res["grantBudget"] = budget
        res["minimumTotalIfGroupAbsent"] = ceil(
            (tested * score.d - score.unknown) / F(worst)
        )
    return res


def dose_from_observers(rows, edges, counts):
    # The original collector has no receipt book. Every outlet number below
    # is an *issuer's* count on one physically identified outgoing side.
    outlet_edges = [
        (i, k)
        for i, row in enumerate(edges)
        for k, j in enumerate(row)
        if j == len(rows)
    ]
    outlet = sum(rows[i][k] for i, k in outlet_edges)
    return dict(
        outletDoors=len(outlet_edges),
        distinctOutletPayers=len({i for i, _ in outlet_edges}),
        positiveOutletPayers=len({i for i, k in outlet_edges if rows[i][k] > 0}),
        outletDebits=outlet,
        waitingReceipts=counts,
        total=sum(counts) + outlet,
    )


def witness19(rows, priority, ids, edges, opening_credit):
    u = ids.index(19)
    peers = priority[u]
    given = rows[u][3:]
    assert peers == [34, 8, 6]
    for payer, number in zip(peers, given):
        j = ids.index(payer)
        assert rows[j][edges[j].index(u)] == number
    return dict(
        payers=peers,
        counts=given,
        receipts=sum(given),
        endCredit=opening_credit + sum(given),
    )


def gates_archive(phase, priority, ids, edges):
    n = len(ids)
    local = {int(z): bytes.fromhex(x) for z, x in phase["gateNeighbourBooks"].items()}
    rows = phase["counts"]
    assert len(rows) == n
    for u, raw in local.items():
        assert rows[ids.index(u)] == [sum(w % 8 == k for w in raw) for k in range(6)]
    for g in GATES:
        assert not sum(rows[g][:3])
        for v in edges[g]:
            side = edges[v].index(g)
            slot = priority[g].index(ids[v])
            assert [w // 8 for w in local[ids[v]] if w % 8 == side] == [
                w // 8 for w in local[g] if w % 8 == slot + 3
            ]
    return [sum(rows[g][3:]) for g in GATES], local


def run():
    ids, edges, _, _, barrier, beta, prior = calibration()
    native = load(HERE.parent / "books.json.gz")
    trials = load(HERE / "mixture.json.gz")
    archive = load(HERE / "columns.json.gz")
    assert prior["parent"]["postflight"] == trials["parent"] == native["parentDigest"]
    eligible = set(range(len(ids))) - set(GATES)

    def field(x, y):
        return Score(
            (x, y),
            archive["columns"],
            archive["scale"],
            edges,
            barrier,
            beta,
            native["openingHand"],
        )

    h, z = field(1, 0), field(0, 1)
    # Compare the solution of the killed system with the earlier two Green columns,
    # through separately certified residuals.
    from forecast import Field

    for g, direct in zip(GATES, (h, z)):
        green = Field(g, GATES)
        assert all(
            direct.lo(i) * green.scale <= (green.middle[i] + green.error[i]) * direct.d
            and direct.hi(i) * green.scale
            >= (green.middle[i] - green.error[i]) * direct.d
            for i in range(len(ids))
        )

    def rlo(i):
        return F(h.lo(i) * z.d, z.hi(i) * h.d)

    def rhi(i):
        return F(h.hi(i) * z.d, z.lo(i) * h.d)

    assert all(z.lo(i) > 0 for i in eligible)
    for top in (7, 3, 18):
        other = eligible - ({7, 3, 18} if top == 18 else {7, 3} if top == 3 else {7})
        assert rlo(top) > max(rhi(i) for i in other)
    assert rhi(14) < min(rlo(i) for i in eligible - {14})
    # Pick rational slopes above each runner-up's certified ratio.
    max7 = (F(1), -F(5163454, 1000000))
    pair = (F(1), -F(3753948, 1000000))
    affine = (F(1), F(4, 5))
    tests = [
        (max7, field(*max7), {7}, None),
        (pair, field(*pair), {3, 7}, None),
        (affine, field(*affine), {3}, DOSE),
    ]
    result = {}
    ref = None
    for trial in native["trials"]:
        if trial["release"] != [0, 5]:
            continue
        s = trial["source"]
        measured, books = gates_archive(
            trial["phases"][0], native["priority"], ids, edges
        )
        if s == 3:
            ref = books
        rows = trial["phases"][0]["counts"]
        observed_funding = dose_from_observers(rows, edges, measured)
        assert (
            observed_funding["total"] == DOSE and observed_funding["outletDoors"] == 430
        )
        assert all(
            sum(r[:3]) - sum(r[3:])
            == (
                (DOSE if i == s else 0)
                - (measured[GATES.index(i)] if i in GATES else 0)
            )
            for i, r in enumerate(rows)
        )
        rectangle = [f.forecast(s, DOSE) for f in (h, z)]
        at_pair = inverse(h, z, [(y, y) for y in measured], ids)
        everywhere = inverse(h, z, rectangle, ids)
        assert (
            set(at_pair) == set(everywhere) == {s}
            and at_pair[s][0] <= DOSE <= at_pair[s][1]
        )
        result[s] = dict(
            counts=measured,
            singleEligibleAtPair=at_pair,
            singleEligibleOverRectangle=everywhere,
            rectangle=rectangle,
            pooledFunding=observed_funding,
            bounds=[
                bounds(
                    f,
                    param,
                    measured,
                    group,
                    eligible,
                    observed_funding["total"] if budget is not None else None,
                )
                for param, f, group, budget in tests
            ],
        )
    additional = {}
    for trial in native["trials"]:
        if trial["source"] != 3 or len(trial["release"]) != 2:
            continue
        label = "sole3" if trial["dose"] else "blank"
        item = witness19(
            trial["phases"][0]["counts"],
            native["priority"],
            ids,
            edges,
            trials["witnessOpeningCredit"],
        )
        assert item["counts"] == ([3093, 5838, 2536] if trial["dose"] else [0, 0, 0])
        assert additional.setdefault(label, item) == item
    reports = []
    assert trials["funding"] == {"7": 15182, "18": 1848}
    assert trials["startCredits"] == native["openingGateCredits"]
    assert {tuple(p["paymentOrder"]) for p in trials["trials"]} == {(7, 18), (18, 7)}
    for phase in trials["trials"]:
        counts, books = gates_archive(phase, native["priority"], ids, edges)
        assert counts == result[3]["counts"] == [9545, 1848]
        assert phase["endCredits"] == [
            a + b for a, b in zip(trials["startCredits"], counts)
        ]
        rows = phase["counts"]
        outlet = 0
        for i, row in enumerate(rows):
            assert len(row) == 6 and min(row) >= 0
            issues = sum(row[:3])
            hand = native["openingHand"][i]
            for k, j in enumerate(edges[i]):
                assert row[k] == issues // 3 + int((k - hand) % 3 < issues % 3)
                if j == len(ids):
                    outlet += row[k]
                else:
                    assert row[k] == rows[j][3 + native["priority"][j].index(ids[i])]
            assert sum(row[3:]) - issues + trials["funding"].get(str(ids[i]), 0) == (
                counts[GATES.index(i)] if i in GATES else 0
            )
        assert (
            outlet
            == phase["terminalCollectorIncrease"]
            == sum(trials["funding"].values()) - sum(counts)
        )
        item = witness19(
            rows, native["priority"], ids, edges, trials["witnessOpeningCredit"]
        )
        assert (
            item["counts"] == [746, 561, 1324]
            and additional.setdefault("mixture", item) == item
        )
        pooled = dose_from_observers(rows, edges, counts)
        assert pooled["total"] == 17030 and pooled["outletDebits"] == outlet

        def first_payers(local_books):
            return [native["priority"][g][(local_books[g][0] % 8) - 3] for g in GATES]

        assert first_payers(ref) == [3, 12] and first_payers(books) == [7, 14]
        reports.append(
            dict(
                pooledFunding=pooled,
                originalFirstPayers=first_payers(ref),
                mixtureFirstPayers=first_payers(books),
                order=phase["paymentOrder"],
                counts=counts,
                endCredits=phase["endCredits"],
                firstDifferentGateEntry=[
                    next(
                        (
                            k
                            for k, (a, b) in enumerate(zip(books[g], ref[g]), 1)
                            if a != b
                        ),
                        None,
                    )
                    for g in GATES
                ],
                incomingBySlot=[r[3:] for r in (rows[0], rows[5])],
                outlet=outlet,
            )
        )
    assert [b["minimumWithAnyHands"] for b in result[3]["bounds"]] == [0, 14872, 7778]
    assert [b["minimumWithAnyHands"] for b in result[7]["bounds"]] == [12355, 16095, 0]
    assert [b["minimumWithCalibratedHands"] for b in result[3]["bounds"]] == [
        0,
        15014,
        12186,
    ]
    assert [b["minimumWithCalibratedHands"] for b in result[7]["bounds"]] == [
        14338,
        16237,
        0,
    ]
    return dict(
        forwarding=len(eligible),
        ratioOrder=[7, 3, 18],
        minimumRatioSite=14,
        target=result,
        mixtureFunding=trials["funding"],
        mixtureReports=reports,
        passiveObserver19=additional,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    r = run()
    text = json.dumps(r, indent=2) + "\n"
    p = HERE / "readings.json"
    if args.record:
        p.write_text(text)
    assert p.read_text() == text
    for site, row in r["target"].items():
        print(
            site,
            row["counts"],
            [
                (b["sites"], b["minimumWithAnyHands"], b["minimumWithCalibratedHands"])
                for b in row["bounds"]
            ],
        )
