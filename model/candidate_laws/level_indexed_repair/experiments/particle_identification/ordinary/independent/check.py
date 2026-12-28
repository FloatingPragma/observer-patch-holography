"""All-hands lower bound from a small graph and a later native failure control."""

from dataclasses import replace
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from measure import collar, neighbours, Settlement

INPUTS = ((648, 651), (649, 651), (699, 697), (702, 697))


def lower(radius, relay_delta=0):
    # Count only receipts forced by neighbours inside this ball. The full graph
    # can send additional receipts from outside it at any permitted time.
    places = {653}
    frontier = places.copy()
    for _ in range(radius):
        frontier = {v for u in frontier for v in neighbours(u)} - places
        places.update(frontier)
    assert all(h < 4**202 for h in places)
    sites = sorted(h for h in places if h % 257 != 139)
    issued = {(u, lane): 0 for u in sites for lane in (0, 1)}
    rows = []
    for t in range(18):
        lane = t % 2
        for u in sites:
            delivered = sum(issued.get((v, 1 - lane), 0) // 3 for v in neighbours(u))
            mobile = 3 + (relay_delta if (u,lane) == (650,1) else 0)
            issued[u, lane] = min(issued[u, lane] + 3, mobile + delivered)
        if lane == 1:
            rows.append(
                dict(
                    visit=(t + 1) // 2,
                    lower=[issued[u, 1] for u, _ in INPUTS],
                    receiverCreditsAtLeast=sum(
                        issued[v, 1] // 3 for v in neighbours(697)
                    ),
                )
            )
    return dict(radius=radius, physicalHomes=len(places), rows=rows)


def late_failure(radius, opening_side):
    g, ix, dist = collar(radius, False)
    mesh = replace(
        g,
        hand=np.full(g.sink + 1, opening_side, np.int32),
        stock=4 * g.active.astype(np.int32),
    )
    bank = Settlement(mesh)
    rx = 2 * ix[697]
    for k in range(1, 24):
        bank.advance(limit=1)
        old = bank.sent.copy()
        before = int(bank.credit[rx])
        bank.advance(limit=1)
        missing = []
        for home, target in INPUTS:
            u = 2 * ix[home] + 1
            side = neighbours(home).index(target)
            issues = (bank.sent[u] - old[u]).tolist()
            if issues[side] == 0:
                missing.append(
                    dict(
                        payer=home,
                        recipient=target,
                        side=side,
                        actualIssues=issues,
                        issuerCredit=int(bank.credit[u]),
                    )
                )
        if missing:
            assert 2 * k + max(dist[h] for h, _ in INPUTS) < radius
            return dict(
                openingSide=opening_side,
                visit=k,
                half=2 * k,
                receiverCreditBefore=before,
                receiverCreditAfter=int(bank.credit[rx]),
                missing=missing,
            )
    raise AssertionError("No missing directed input at the tested horizon")


def run():
    small, short = lower(7), lower(6)
    assert all(row["lower"] == [3 * row["visit"]] * 4 for row in small["rows"])
    assert small["rows"][-1]["receiverCreditsAtLeast"] >= 23
    controls = [late_failure(46, side) for side in range(3)]
    assert controls == [late_failure(48, side) for side in range(3)]
    return dict(
        allHands=small, radiusSixBound=short, nativeLaterCounterexamples=controls
    )


if __name__ == "__main__":
    path = HERE / "readings.json"
    result = json.dumps(run(), indent=2) + "\n"
    if sys.argv[1:] == ["--write"]:
        path.write_text(result)
    else:
        assert path.read_text() == result
    print(
        "Verified all-hands input guarantee and three later missed contacts under native service."
    )
