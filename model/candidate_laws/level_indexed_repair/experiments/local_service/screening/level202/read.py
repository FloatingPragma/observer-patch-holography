"""Independent archive reader, using only bilateral door counts and local gate words."""

import argparse
from collections import Counter
from fractions import Fraction
import gzip
import json
from math import ceil, floor
from pathlib import Path
import struct
import sys
from hashlib import sha256

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from forecast import DOSE, GATES, SOURCES, calibration, fields


def unknown_dose(field, source, rectangle):
    """Necessary integer doses for any pair of readings in the rectangle."""
    low, high = 1, None
    for h, (lower_count, upper_count) in zip(field, rectangle, strict=True):
        a = h.middle[source] - h.error[source]
        b = h.middle[source] + h.error[source]
        assert min(a, b) > 0
        low = max(low, lower_count, ceil(Fraction(lower_count * h.scale - h.radius, b)))
        bound = floor(Fraction(upper_count * h.scale + h.radius, a))
        high = bound if high is None else min(high, bound)
    return [low, high] if low <= high else None


def checked():
    raw = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    ids, edges, _, _, _, _, survey = calibration()
    n = len(ids)
    assert (
        raw["calibration"] == survey["coverage"]
        and raw["parentDigest"] == survey["parent"]["postflight"]
    )
    assert raw["gates"] == list(GATES)
    pos = {u: i for i, u in enumerate(ids)}
    priority = raw["priority"]
    assert len(priority) == n
    sidebook = [{ids[j] for j in row if j != n} for row in edges]
    for row, physical in zip(priority, sidebook, strict=True):
        assert len(row) == 3 and physical == set(x for x in row if x >= 0)
    reverse = [
        [priority[j].index(ids[i]) if j != n else None for j in row]
        for i, row in enumerate(edges)
    ]
    aperture = set(GATES) | set.union(*(sidebook[u] for u in GATES))
    field = fields()
    joint = [field[g, GATES] for g in GATES]
    reports, totals, first, single, staged, grant_counts = [], {}, {}, {}, {}, Counter()
    for t in raw["trials"]:
        source, dose, order = t["source"], t["dose"], tuple(t["release"])
        assert (
            source in SOURCES
            and t["grantAtLocalVersion"] == raw["openingSourceVersions"][str(source)]
        )
        grant_counts[source, dose, order] += 1
        held = set(order)
        stock = [0] * n
        stock[source] = dose
        last = list(raw["openingGateCredits"])
        hand = list(raw["openingHand"])
        assert len(hand) == n and all(k in (0, 1, 2) for k in hand)
        sink_total = 0
        doors = [[0, 0, 0] for _ in ids]
        readings = []
        for phase, (site, p) in enumerate(
            zip((source, *order), t["phases"], strict=True)
        ):
            if phase:
                held.remove(site)
            assert (
                p["source"] == site
                and p["held"] == sorted(held)
                and p["units"] == stock[site]
            )
            rows = p["counts"]
            assert len(rows) == n and all(len(r) == 6 and min(r) >= 0 for r in rows)
            gate_books = {
                int(u): bytes.fromhex(book)
                for u, book in p["gateNeighbourBooks"].items()
            }
            assert set(gate_books) == aperture
            for u, words in gate_books.items():
                i = pos[u]
                hist = Counter(w & 7 for w in words)
                assert max(hist, default=0) <= 5 and rows[i] == [
                    hist[k] for k in range(6)
                ]
                output = [w & 7 for w in words if (w & 7) < 3]
                assert all(k == (hand[i] + t) % 3 for t, k in enumerate(output))
            # The waiting residents and their actual payers certify every payload
            # and its contact-relative order at the two gates, in both directions.
            for u in GATES:
                for side, v in enumerate(edges[u]):
                    for a, b in ((u, v), (v, u)):
                        send = edges[a].index(b)
                        recv = 3 + reverse[a][send]
                        sent = bytes(
                            w >> 3 for w in gate_books[ids[a]] if w & 7 == send
                        )
                        received = bytes(
                            w >> 3 for w in gate_books[ids[b]] if w & 7 == recv
                        )
                        assert sent == received
            issues = 0
            for i, row in enumerate(rows):
                paid = sum(row[:3])
                issues += paid
                # Verify the starting direction and the ordinary three-door cycle
                # even at forwarding sites with only side histograms preserved.
                for k, j in enumerate(edges[i]):
                    assert row[k] == paid // 3 + (((k - hand[i]) % 3) < paid % 3)
                    doors[i][k] += row[k]
                    if j == n:
                        sink_total += row[k]
                    else:
                        assert row[k] == rows[j][3 + reverse[i][k]]
                hand[i] = (hand[i] + paid) % 3
                stock[i] += sum(row[3:]) - paid
                assert stock[i] >= 0 and (i in held or stock[i] == 0)
            assert sum(stock) + sink_total == dose and issues == p["nativeIssues"]
            rates, observations = {}, {}
            end = p["gateEndCredits"]
            for ix, g in enumerate(GATES):
                receipts = sum(rows[g][3:])
                assert last[ix] + receipts == end[ix]
                if g in held:
                    assert not sum(rows[g][:3])
                    band = field[g, tuple(sorted(held))].limits(site, p["units"])
                    assert band[0] <= receipts <= band[1]
                    rates[str(g)] = band
                    observations[str(g)] = receipts
                    if phase == 1 and len(order) == 2:
                        opening_lo, opening_hi = field[site, GATES].limits(source, dose)
                        single_field = field[g, (g,)]
                        prior_band = [
                            single_field.limits(site, opening_lo)[0],
                            single_field.limits(site, opening_hi)[1],
                        ]
                        assert prior_band[0] <= receipts <= prior_band[1]
                        staged[source, dose, g] = stock[g]
                elif len(order) == 1 and phase == 0:
                    assert stock[g] == 0
            if phase == 0 and len(order) == 1:
                single[source, dose, order[0]] = stock[order[0]]
            if phase == 0 and len(order) == 2:
                pair = [stock[g] for g in GATES]
                assert pair == first.setdefault((source, dose), pair)
            entry = dict(
                workingSource=site,
                unitsAvailable=p["units"],
                held=sorted(held),
                gateClosingCredits=end,
                heldReceiptBounds=rates,
                heldReceipts=observations,
                issues=issues,
                cumulativeOutlet=sink_total,
            )
            if phase == 1 and len(order) == 2:
                entry["preAdmissionForecastExtraAtRemainingGate"] = prior_band
            readings.append(entry)
            last = end
        assert sink_total == dose
        digest = sha256(b"".join(struct.pack("<3q", *r) for r in doors)).hexdigest()
        assert (
            digest == t["finalDoorDigest"] == totals.setdefault((source, dose), digest)
        )
        reports.append(
            dict(source=source, dose=dose, release=list(order), phases=readings)
        )
    assert grant_counts == Counter(
        [(s, DOSE, o) for s in SOURCES for o in ((5, 0), (0, 5), (0,), (5,))]
        + [(3, 0, (5, 0))]
    )
    assert all(staged[s, DOSE, g] == single[s, DOSE, g] for s in SOURCES for g in GATES)
    inverse = {}

    # Once the lab states exactly one forwarding station was funded, its label,
    # dose, and opening rotor phases are unnecessary. Use only the two counts.
    def candidates(rectangle):
        return {
            str(u): interval
            for i, u in enumerate(ids)
            if u not in GATES
            and (interval := unknown_dose(joint, i, rectangle)) is not None
        }

    for s in SOURCES:
        counts = first[s, DOSE]
        observed = candidates([(c, c) for c in counts])
        rectangle = [h.limits(s, DOSE) for h in joint]
        guaranteed = candidates(rectangle)
        assert set(observed) == set(guaranteed) == {str(s)}
        assert observed[str(s)][0] <= DOSE <= observed[str(s)][1]
        inverse[str(s)] = dict(
            counts=counts,
            candidatesAtObservedCounts=observed,
            forecastRectangle=rectangle,
            candidatesAnywhereInRectangle=guaranteed,
            allForwardingStations=len(ids) - len(GATES),
        )
    return dict(
        calibratedPrior=raw["calibration"],
        gateOpeningCredits=raw["openingGateCredits"],
        archiveSourceVersions=raw["openingSourceVersions"],
        fields={str((g, held)): h.describe() for (g, held), h in field.items()},
        singleSourcePositiveIntegerDose=inverse,
        exposures=reports,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    body = json.dumps(checked(), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(body)
    assert path.read_text() == body
    print(
        "Verified all fresh grants, paired gate tickets, bounded forecasts and staged clearances."
    )
