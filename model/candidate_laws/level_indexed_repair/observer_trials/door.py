"""Exact Green-column certificate, shared current and local funding meters."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import ceil, floor

PAIR = READERS = (0, 5)
D = 2**45


def laplacian(edges, values):
    extended = [*values, 0]
    return [
        3 * extended[i] - sum(extended[j] for j in row) for i, row in enumerate(edges)
    ]


def predictions(edges, certificate):
    hA, hB, w = certificate
    n = len(edges)
    lw = laplacian(edges, w)
    assert min(lw) > 0 and min(w) > 0
    inv = Q(max(w), min(lw))
    hrs = []
    for s, h in zip(PAIR, (hA, hB)):
        err = max(abs(z - D * int(i == s)) for i, z in enumerate(laplacian(edges, h)))
        hrs.append(err)
    eps = inv * Q(max(hrs), D)
    hp = [[Q(z, D) for z in h] for h in (hA, hB)]
    assert all(min(h) >= -eps for h in hp)
    a, b = PAIR
    predictions = {}
    for source, h in zip(PAIR, hp):
        A, B = h[a], h[b]
        assert min(A, B) > eps
        p = A / (A + B)
        lo = (A - eps) / (A + B)
        hi = (A + eps) / (A + B)
        # For independent absolute errors <=eps in both positive endpoint drifts,
        # the extrema of x/(x+y) occur at (A-eps,B+eps) and (A+eps,B-eps).
        dp = hi - p
        g = [(1 - p) * x - p * y for x, y in zip(*hp)]
        dg = eps + dp * max(abs(x + y) for x, y in zip(*hp))
        ext = [*g, Q(0)]
        C = Q(0)
        for i, row in enumerate(edges):
            triple = [
                ext[j] + (1 - p) * ((i, j) == (a, b)) - p * ((i, j) == (b, a))
                for j in row
            ]
            mean = sum(triple) / 3
            C += max(abs(v - mean) for v in triple)
        # Site contributions change by at most twice a coefficient error.
        total = C + abs(g[a] - g[b]) + 2 * n * (dg + dp) + 2 * dg
        predictions[str(source)] = dict(
            shareCentre=str(p),
            shareLo=str(lo),
            shareHi=str(hi),
            allWindowErrorUpper=str(total),
        )
    return dict(
        stations=n,
        barrierMinLaplacian=min(lw),
        barrierMax=max(w),
        greenResidualNumerators=hrs,
        greenScale=D,
        greenAbsoluteError=str(eps),
        sources=predictions,
    )


def limits(design, n):
    return [
        ceil(Q(design["shareLo"]) * n - Q(design["allWindowErrorUpper"])),
        floor(Q(design["shareHi"]) * n + Q(design["allWindowErrorUpper"])),
    ]


def detector(books, u, v):
    own, peer = books[str(u)], books[str(v)]
    outgoing = own["near"].index(v)
    incoming = 3 + own["priority"].index(v)
    counts = {u: own["sent"][outgoing], v: peer["sent"][peer["near"].index(u)]}
    c, d = own["credit"], own["debit"]
    records = []
    for w in bytes.fromhex(own["words"]):
        k = w & 7
        if k < 3:
            d += 1
        else:
            c += 1
        if k in (outgoing, incoming):
            sender = u if k == outgoing else v
            counts[sender] += 1
            records.append(([sender, counts[sender], w >> 3], [c, c + d]))
    return records


def read(books, source, grants, forecast):
    a, b = PAIR
    rec = [detector(books, a, b), detector(books, b, a)]
    ids = [[r[0] for r in seq] for seq in rec]
    assert ids[0] == ids[1]
    samples = {}
    for n in forecast["heldExposures"]:
        kept = ids[0][1 : n + 1]
        assert len(kept) == n
        observed = sum(r[0] == a for r in kept)
        correct, wrong = [
            limits(forecast["sources"][str(s)], n)
            for s in (source, b if source == a else a)
        ]
        samples[str(n)] = dict(
            adaIssued=observed,
            beaIssued=n - observed,
            forecast=correct,
            passed=correct[0] <= observed <= correct[1],
            otherSourceForecast=wrong,
            wrongSourcePassed=wrong[0] <= observed <= wrong[1],
            cutRecords=[
                dict(
                    ticket=ids[0][i],
                    adaCreditVersion=rec[0][i][1],
                    beaCreditVersion=rec[1][i][1],
                )
                for i in (0, n)
            ],
        )
    # Any crossing-to-crossing window is a difference of two corrected count prefixes.
    # Use the rational share midpoint; include the small uncertainty in that share.
    design = forecast["sources"][str(source)]
    p = Q(design["shareCentre"])
    dp = Q(design["shareHi"]) - p
    count = 0
    residuals = []
    for i, (sender, _, _) in enumerate(ids[0], 1):
        count += sender == a
        residuals.append(count - p * i)
    worst = max(residuals) - min(residuals)
    assert worst + len(residuals) * dp <= Q(design["allWindowErrorUpper"])
    return dict(
        grants=grants,
        allShared=len(ids[0]),
        localWords=sum(len(b["words"]) // 2 for b in books.values()),
        testedWindows=len(residuals) * (len(residuals) - 1) // 2,
        maxWindowDiscrepancyAboutCentre=str(worst),
        exposures=samples,
    )


def local_meter(book, reader, peer):
    """Read only this resident's words. The far endpoint supplies no clock."""
    outgoing = book["near"].index(peer)
    incoming = 3 + book["priority"].index(peer)
    credit = book["credit"]
    debit = book["debit"]
    cuts = []
    for word in bytes.fromhex(book["words"]):
        side = word & 7
        if side < 3:
            debit += 1
        else:
            assert side < 6
            credit += 1
        if side in (outgoing, incoming):
            received = int(side == incoming)
            cuts.append(
                dict(
                    receiver=reader if received else peer,
                    credit=credit,
                    version=debit + credit,
                    net=debit - credit,
                    corrected=debit - credit + received,
                )
            )
    return cuts


def audit(books, injections):
    left, right = (
        local_meter(books[str(u)], u, v) for u, v in (READERS, READERS[::-1])
    )
    assert [cut["receiver"] for cut in left] == [cut["receiver"] for cut in right]
    totals = [0, 0]
    truth = []
    for item in injections:
        totals = [
            total + item["sources"].count(site) for total, site in zip(totals, READERS)
        ]
        truth.extend([totals] * item["crossings"])
    assert len(left) == len(truth)
    counts = Counter()
    examples = {}
    for start, end in combinations(range(len(left)), 2):
        actual = [b - a for a, b in zip(truth[start], truth[end])]
        estimates = {}
        for column in ("net", "corrected"):
            estimates[column] = [
                book[end][column] - book[start][column] for book in (left, right)
            ]
            if estimates[column] != actual:
                counts[column + "Misses"] += 1
                if column not in examples:
                    examples[column] = dict(
                        crossings=[start + 1, end + 1],
                        actual=actual,
                        estimate=estimates[column],
                        localCuts=[[book[start], book[end]] for book in (left, right)],
                    )
        counts["windows"] += 1
        if all(n > 0 for n in actual):
            counts["bothEndpointsFunded"] += 1
    return dict(
        crossings=len(left),
        windows=counts["windows"],
        bothFunded=counts["bothEndpointsFunded"],
        correctedMisses=counts["correctedMisses"],
        uncorrectedMisses=counts["netMisses"],
        examples=examples,
        closedLocalReadings=[
            sum(1 if w & 7 < 3 else -1 for w in bytes.fromhex(books[str(u)]["words"]))
            for u in READERS
        ],
    )
