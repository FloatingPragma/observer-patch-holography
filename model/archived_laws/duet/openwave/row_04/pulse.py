"""Retrospective OW-04 check on the single-surplus ExponentialRepair archive."""

import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from math import comb, exp, sqrt
from pathlib import Path


ARCHIVE = Path(__file__).with_name("reserve_pulse.json.gz")
RECEIPT = Path(__file__).with_suffix(".json")
ARCHIVE_HASH = "d701b25e7b42d9d9d0717b35c176479659b748cb989ecef9a085510759f2e5db"
JOURNAL_HASH = "88d6150851dd5ac7c03c6b93323383335aac41c14c2a4d8ec6af88680297d163"


def delivered():
    packet = ARCHIVE.read_bytes()
    if sha256(packet).hexdigest() != ARCHIVE_HASH:
        raise ValueError("Archive checksum mismatch")
    run = json.loads(gzip.decompress(packet))["actual"]
    rows = run["journal"]
    encoded = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    if sha256(encoded).hexdigest() != JOURNAL_HASH or run["journal_sha256"] != JOURNAL_HASH:
        raise ValueError("Journal checksum mismatch")

    # Audit the local predecessor chains and reconstruct delivery. Event IDs
    # identify packets for the join. The reader below receives no such IDs.
    last = {}
    tick = [0] * 20
    price = [7] + [6] * 19
    copies = [set() for _ in tick]
    neighbours = [set() for _ in tick]
    reports = []
    for index, row in enumerate(rows):
        homes = row["homes"]
        before = row["before"]["reserve2"]
        assert row["parents"] == sorted({last[h] for h in homes if h in last})
        assert before == [price[h] for h in homes]
        ready = []
        for h, reply in zip(homes, row["quantum"], strict=True):
            assert reply["home"] == h and reply["kind"] == "readiness"
            assert reply["answer"] in ("ready", "wait")
            assert reply["store_levels"][0] == [price[h], 0]
            ready.append(reply["answer"] == "ready")
            tick[h] += ready[-1]
            last[h] = index
            copies[h].add(index)
            if row["kind"] == "load":
                neighbours[h].update(set(homes) - {h})
        assert row["local_ticks"] == [tick[h] for h in homes]
        moved = row["outcome"] == "transferred"
        if moved:
            assert row["kind"] == "reserve" and all(ready) and sorted(before) == [6, 7]
            a, b = homes
            price[a], price[b] = price[b], price[a]
        assert row["after"]["reserve2"] == [price[h] for h in homes]
        if moved or row["kind"] == "load":
            reports.append((moved, homes, before, row["local_ticks"], ready))
    for _ in range(run["delivery_versions"]):
        copies = [c.union(*(copies[j] for j in neighbours[h])) for h, c in enumerate(copies)]
    assert all(len(c) == len(rows) for c in copies)
    return reports, dict(events=len(rows), recipients=len(copies), versions=run["delivery_versions"])


def itinerary(reports):
    """Match departures by each sender's own successful tick count."""
    departures = defaultdict(list)
    for moved, homes, before, ticks, _ in reports:
        if moved:
            k = before.index(7)
            departures[homes[k]].append((ticks[k], homes[1 - k], ticks[1 - k]))
    for visits in departures.values():
        visits.sort(reverse=True)
    holder, arrival, leg = 0, 0, "outbound"
    windows = defaultdict(list)
    legs = {"outbound": [], "return": []}
    while departures[holder]:
        end, receiver, received = departures[holder].pop()
        assert end > arrival
        windows[holder].append((arrival, end, leg))
        legs[leg].append(dict(sender=holder, sent_tick=end, receiver=receiver, received_tick=received))
        holder, arrival = receiver, received
        if holder == 19:
            leg = "return"
        elif holder == 0 and leg == "return":
            break
    assert holder == 0 and leg == "return" and not any(departures.values())
    return windows, {leg: dict(moves=len(v), first=v[0], last=v[-1]) for leg, v in legs.items()}


def fixed_edge_test(discordant):
    """Condition separately on each edge's holder and sole-ready margins.

    Under fixed endpoint biases, given n discordances, r lower-home holds
    and s lower-home successes, their overlap k is hypergeometric. Exactly
    r+s-2k successes belong to the empty partner. Convolve integer counts.
    """
    observed = informative = 0
    ways = Counter({0: 1})
    for pairs in discordant.values():
        n = len(pairs)
        r = sum(held for held, ready in pairs)
        s = sum(ready for held, ready in pairs)
        observed += sum(held != ready for held, ready in pairs)
        weights = {
            r + s - 2 * k: comb(s, k) * comb(n - s, r - k)
            for k in range(max(0, r + s - n), min(r, s) + 1)
        }
        assert sum(weights.values()) == comb(n, r)
        informative += len(weights) > 1
        combined = Counter()
        for score, count in ways.items():
            for offset, weight in weights.items():
                combined[score + offset] += count * weight
        ways = combined
    total = sum(ways.values())
    tail = sum(weight for score, weight in ways.items() if score >= observed)
    return dict(
        informative_edges=informative,
        expected_empty_only=sum(score * weight for score, weight in ways.items()) / total,
        tail_numerator=tail,
        tail_denominator=total,
        upper_tail=tail / total,
    )


def summarize(questions):
    counts = Counter()
    discordant = defaultdict(list)
    for homes, before, ready in questions:
        holder = before.index(7)
        counts[ready[holder], ready[1 - holder]] += 1
        if sum(ready) == 1:
            low = homes.index(min(homes))
            discordant[tuple(sorted(homes))].append((holder == low, ready[low]))
    empty = counts[False, True]
    loaded = counts[True, False]
    n = empty + loaded
    return dict(
        questions=len(questions),
        both_ready=counts[True, True],
        both_wait=counts[False, False],
        empty_only=empty,
        holder_only=loaded,
        blind_upper_tail=sum(comb(n, i) for i in range(empty, n + 1)) / 2**n,
        fixed_edge=fixed_edge_test(discordant),
    )


def collect(records=None):
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    reports, delivery = delivered() if records is None else records
    windows, route = itinerary(reports)
    groups = {key: [] for key in ("all", "outbound", "return", "away_from_0_and_19")}
    empty = Counter()
    for moved, homes, before, ticks, ready in reversed(reports):
        if moved:
            continue
        if 7 not in before:
            low = homes.index(min(homes))
            empty[ready[low], ready[1 - low]] += 1
            continue
        k = before.index(7)
        # Arrival and departure both increment the clock. A wait can share
        # the arrival tick. No prior load question shares the departure tick.
        (leg,) = (key for start, end, key in windows[homes[k]] if start <= ticks[k] < end)
        question = (homes, before, ready)
        groups["all"].append(question)
        groups[leg].append(question)
        if 0 not in homes and 19 not in homes:
            groups["away_from_0_and_19"].append(question)
    p = exp(-(3 - (3 + sqrt(5)) / 2) / 16)
    q = p * exp(-1 / 32)
    return dict(
        source_sha256=ARCHIVE_HASH,
        journal_sha256=JOURNAL_HASH,
        delivery=delivery,
        route=route,
        visited_homes=len(windows),
        motion=[edge_scores(reports, p, skip) for skip in (0, 128)],
        predicted=dict(
            empty_ready=round(p, 12),
            holder_ready=round(q, 12),
            empty_given_discordance=round(p * (1 - q) / (p + q - 2 * p * q), 12),
            price_blind_given_discordance=0.5,
        ),
        empty_pairs=dict(
            questions=sum(empty.values()),
            both_ready=empty[True, True],
            both_wait=empty[False, False],
            lower_only=empty[True, False],
            higher_only=empty[False, True],
        ),
        comparisons={key: summarize(rows) for key, rows in groups.items()},
    )


def edge_scores(reports, p, skip):
    """Use the common endpoint order on each edge, retaining wait answers."""
    series = defaultdict(list)
    for moved, homes, _, _, ready in reports:
        if not moved:
            i = homes.index(min(homes))
            series[tuple(sorted(homes))].append(int(ready[1 - i]) - int(ready[i]))
    scores = Counter()
    for values in series.values():
        z = values[skip:]
        scores.update(a * (b - c) for a, b, c in zip(z, z[1:], z[2:]))
    count = sum(scores.values())
    total = sum(v * n for v, n in scores.items())
    return dict(
        edges=len(series),
        skipped_per_edge=skip,
        triples=count,
        counts={str(k): scores[k] for k in range(-2, 3)},
        total=total,
        mean=total / count,
        blind_sd=round(2 * p * (1 - p) * sqrt(2 / count), 12),
    )


def verify(records=None):
    receipt = collect(records)
    if json.loads(RECEIPT.read_text(encoding="utf-8")) != receipt:
        raise ValueError("Pulse receipt differs from the delivered records")
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--write", action="store_true")
    modes.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = collect() if args.write else verify()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result["comparisons"]["all"], indent=2))
