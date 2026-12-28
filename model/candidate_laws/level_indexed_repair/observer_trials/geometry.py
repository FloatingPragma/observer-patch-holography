"""Test the full causal order, station clocks, and two alternative geometric embeddings."""

from collections import Counter
from fractions import Fraction
from graphlib import TopologicalSorter
from itertools import pairwise
from math import isqrt
from hashlib import sha256
from pathlib import Path
import gzip
import json

import numpy as np
import tickets

DATA = Path(__file__).resolve().parent / "data"


def concatenate(prefix, suffix):
    result = {s: b.copy() for s, b in prefix.items()}
    for s, b in suffix.items():
        if s not in prefix:
            result[s] = b
            continue
        old = bytes.fromhex(prefix[s]["words"])
        assert b["credit"] == prefix[s]["credit"] + sum((w & 7) >= 3 for w in old)
        assert b["debit"] + b["credit"] == prefix[s]["debit"] + prefix[s][
            "credit"
        ] + len(old)
        result[s]["words"] += b["words"]
    return result


def decode(records, sink):
    """Give each endpoint one stable key. A payment has two distinct endpoints."""
    before, after, payload = {}, {}, {}
    for site, book in records.items():
        home = int(site)
        sent = list(book["sent"])
        received = Counter()
        prior = None
        for word in bytes.fromhex(book["words"]):
            slot = word & 7
            if slot < 3:
                sent[slot] += 1
                event = (home, slot, sent[slot], 0)
            else:
                sender = book["priority"][slot - 3]
                peer = records[str(sender)]
                side = peer["near"].index(home)
                received[sender, side] += 1
                event = (sender, side, peer["sent"][side] + received[sender, side], 1)
            assert event not in before
            before[event] = [] if prior is None else [prior]
            after[event] = []
            payload[event] = word >> 3
            prior = event
    for event in before:
        sender, side, ordinal, is_receipt = event
        if is_receipt:
            issue = (sender, side, ordinal, 0)
            assert payload[event] == payload[issue]
            before[event].append(issue)
        elif records[str(sender)]["near"][side] != sink:
            assert (sender, side, ordinal, 1) in before
        for earlier in before[event]:
            after[earlier].append(event)
    return before, after


def reachable(edges, start):
    seen, pending = {start}, [start]
    while pending:
        for event in edges[pending.pop()]:
            if event not in seen:
                seen.add(event)
                pending.append(event)
    return seen


def interval(records, sink, start, end):
    before, after = decode(records, sink)
    events = reachable(after, start) & reachable(before, end)
    assert start in events and end in events
    edges = {e: [p for p in before[e] if p in events] for e in sorted(events)}
    ordered = list(TopologicalSorter(edges).static_order())
    position = {e: i for i, e in enumerate(ordered)}
    ancestors, heights = [], []
    for e in ordered:
        mask, height = 0, 1
        for p in edges[e]:
            i = position[p]
            mask |= ancestors[i] | (1 << i)
            height = max(height, heights[i] + 1)
        ancestors.append(mask)
        heights.append(height)
    return ordered, ancestors, max(heights)


def verify_coordinates(points, ancestors):
    """For each point compare its complete graph past to its Minkowski past."""
    prefixes = {}
    for axis in (0, 1):
        order = sorted(range(len(points)), key=lambda i: points[i][axis])
        assert len({p[axis] for p in points}) == len(points)
        prefix = 0
        for i in order:
            if axis == 0:
                prefixes[i] = prefix
            else:
                assert prefixes[i] & prefix == ancestors[i]
            prefix |= 1 << i


def embed(core, ordered, ancestors):
    position = {e: i for i, e in enumerate(ordered)}
    indices = [position[e] for e in core]
    assert all(ancestors[j] & (1 << i) for i, j in zip(indices, indices[1:]))
    full_core = set(core)
    off = [i for i, e in enumerate(ordered) if e not in full_core]
    assert all(ancestors[j] & (1 << i) for i, j in zip(off, off[1:]))
    assert core[0] == ordered[0] and core[-1] == ordered[-1]
    # After division by scale the probe positions are (k,k) in every run.
    scale = len(off) + 1
    points = {i: (k * scale, k * scale) for k, i in enumerate(indices)}
    for j, i in enumerate(off, 1):
        past = max(k for k, c in enumerate(indices) if ancestors[i] & (1 << c))
        future = next(k for k, c in enumerate(indices) if ancestors[c] & (1 << i))
        points[i] = (past * scale + j, (future - 1) * scale + j)
    coordinates = [points[i] for i in range(len(ordered))]
    verify_coordinates(coordinates, ancestors)
    return [
        dict(endpoint=ordered[i], u=points[i][0], v=points[i][1], denominator=scale)
        for i in off
    ]


def source_ticket(book, credit):
    current = book["credit"]
    counts = list(book["sent"])
    matches = []
    for word in bytes.fromhex(book["words"]):
        side = word & 7
        if side >= 3:
            current += 1
        else:
            counts[side] += 1
            if current == credit:
                matches.append((0, side, counts[side], 0))
    (ticket,) = matches
    return ticket


def strict_coordinates(core, ordered, past):
    extra = embed(core, ordered, past)
    scale = len(extra) + 1
    points = {event: (k * scale, k * scale) for k, event in enumerate(core)}
    points.update({tuple(row["endpoint"]): (row["u"], row["v"]) for row in extra})
    return points, scale


def adjacent_axes(coordinates):
    ranks = [
        {
            event: i
            for i, event in enumerate(
                sorted(coordinates, key=lambda e: coordinates[e][axis])
            )
        }
        for axis in (0, 1)
    ]
    options = {}
    for event in coordinates:
        if event[3]:
            continue
        receipt = event[:3] + (1,)
        if receipt in coordinates:
            options[event[:3]] = {
                axis
                for axis, rank in enumerate(ranks)
                if rank[receipt] == rank[event] + 1
            }
            assert options[event[:3]], (
                "No free null coordinate on this strict realizer",
                event,
            )
    return options


def check_minkowski(points, order, ancestors, assignments, tracks):
    # This reader checks t,x and the physical light-cone inequality for every
    # ordered pair. It does not reuse the coordinate-rank test or its tie logic.
    u, v = np.asarray([points[event] for event in order], dtype=np.int64).T
    t, x = u + v, v - u
    assert max(np.max(np.abs(t)), np.max(np.abs(x))) < 2**60
    null_count = 0
    for i in range(len(order)):
        dt, dx = t[i] - t, np.abs(x[i] - x)
        causal = (dt > 0) & (dt >= dx)
        encoded = int.from_bytes(
            np.packbits(causal, bitorder="little").tobytes(), "little"
        )
        assert encoded == ancestors[i]
        null_count += np.count_nonzero((dt > 0) & (dt == dx))
    index = {event: i for i, event in enumerate(order)}
    for ticket in assignments:
        a, b = index[ticket + (0,)], index[ticket + (1,)]
        assert t[b] > t[a] and t[b] - t[a] == abs(x[b] - x[a])
    assert null_count == len(assignments)

    local_segments = 0
    for track in tracks.values():
        for first, second in zip(track, track[1:]):
            a, b = index[first], index[second]
            assert t[b] - t[a] > abs(x[b] - x[a])
            local_segments += 1
    return dict(
        nullTickets=int(null_count),
        stations=len(tracks),
        timelikeStationLinks=local_segments,
    )


def station_tracks(books, points):
    """Recover the journal order using sender/side/ordinal/endpoint keys."""
    tracks = {}
    for key, book in books.items():
        u_site = int(key)
        sent = list(book["sent"])
        incoming = {}
        track = []
        pages = []
        for page, word in enumerate(bytes.fromhex(book["words"])):
            op = word & 7
            if op < 3:
                sent[op] += 1
                event = (u_site, op, sent[op], 0)
            else:
                s = book["priority"][op - 3]
                sb = books[str(s)]
                side = sb["near"].index(u_site)
                incoming[s, side] = incoming.get((s, side), sb["sent"][side]) + 1
                event = (s, side, incoming[s, side], 1)
            if event in points:
                pages.append(page)
                track.append(event)
        if track:
            assert pages[-1] - pages[0] + 1 == len(pages)
            tracks[u_site] = track
    return tracks


def clock_marks(track):
    """Put receipts at consecutive integer times, with intervening debits strictly between."""
    marks = [None] * len(track)
    last = -1
    credit = -1
    for i, event in enumerate(track):
        if event[-1] == 1:
            for j in range(last + 1, i + 1):
                marks[j] = credit + Fraction(j - last, i - last)
            last, credit = i, credit + 1
    for j in range(last + 1, len(track)):
        marks[j] = credit + Fraction(j - last, len(track) - last)
    assert all(a < b for a, b in pairwise(marks))
    assert [m for e, m in zip(track, marks) if e[-1]] == list(range(credit + 1))
    return marks


def bound(arm):
    points = arm["points"]
    denom = arm["denominator"]
    max_ratio = Fraction(0)
    segments = complete_ticks = 0
    for path in arm["tracks"].values():
        timings = clock_marks(path)
        complete_ticks += max(0, sum(e[3] for e in path) - 1)
        for (a, b), (s, t) in zip(pairwise(path), pairwise(timings)):
            du, dv = (points[b][i] - points[a][i] for i in (0, 1))
            assert du > 0 and dv > 0
            ratio = (denom * (t - s)) ** 2 / (du * dv)
            max_ratio = max(max_ratio, ratio)
            segments += 1
    midtimes = [Fraction(u + v, 2 * denom) for u, v in points.values()]
    assert min(midtimes) >= 0
    return dict(
        segments=segments,
        receiptIntervals=complete_ticks,
        nullTransfers=len(arm["axes"]),
        maxSquaredRatio=str(max_ratio),
        maxTime=str(max(midtimes)),
    )


def tie_at_receipt(points, tickets, allowed):
    """Change only a selected issue's coordinate; retain *every* receipt's original position."""
    out = {event: list(position) for event, position in points.items()}
    axes = {}
    for ticket in tickets:
        axis = min(allowed[ticket])
        axes[ticket] = axis
        out[ticket + (0,)][axis] = points[ticket + (1,)][axis]
    return out, axes


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def receipt_marks(books, site):
    marks = {}
    book = books[str(site)]
    tick = book["credit"]
    sequence = {}
    for word in bytes.fromhex(book["words"]):
        slot = (word & 7) - 3
        if slot < 0:
            continue
        tick += 1
        sender = book["priority"][slot]
        peer = books[str(sender)]
        door = peer["near"].index(site)
        pair = (sender, door)
        sequence[pair] = sequence.get(pair, peer["sent"][door]) + 1
        marks[(*pair, sequence[pair], 1)] = tick
    return marks


def clock_brackets(books, core, order, ancestors, tracks, extras):
    """A whole station tick, including a reserve receipt, causally enclosed by two probe detections."""
    index = {e: i for i, e in enumerate(order)}
    detections = core[1::2]

    def precedes(a, b):
        return a == b or bool(ancestors[index[b]] & (1 << index[a]))

    candidates = []
    for site, track in tracks.items():
        entered = [e for e in track if e[-1]]
        signal_receipts = {e for e in entered if e[:3] in extras}
        if not signal_receipts:
            continue
        marks = receipt_marks(books, site)
        for a, b in pairwise(entered):
            if a not in signal_receipts and b not in signal_receipts:
                continue
            assert marks[b] == marks[a] + 1
            lo = next(
                (
                    i
                    for i in reversed(range(len(detections)))
                    if precedes(detections[i], a)
                ),
                None,
            )
            hi = next((i for i, e in enumerate(detections) if precedes(b, e)), None)
            if lo is None or hi is None:
                continue
            assert lo < hi
            candidates.append(
                dict(
                    site=site,
                    fromProbeReceipt=lo + 1,
                    toProbeReceipt=hi + 1,
                    transfersBetweenDetections=hi - lo,
                    detectorTickets=[detections[lo], detections[hi]],
                    localReceiptTickets=[a, b],
                    independentReceipt=[a in signal_receipts, b in signal_receipts],
                    credits=[marks[a], marks[b]],
                )
            )
    if not candidates:
        return {}
    candidates.sort(
        key=lambda r: (
            r["transfersBetweenDetections"],
            r["fromProbeReceipt"],
            r["site"],
        )
    )
    for candidate in candidates:
        stations = [
            books[str(e[0])]["near"][e[1]] for e in candidate["detectorTickets"]
        ]
        candidate["detectorStations"] = stations
        candidate["detectorCredits"] = [
            receipt_marks(books, site)[e]
            for site, e in zip(stations, candidate["detectorTickets"], strict=True)
        ]
    return dict(
        candidates=len(candidates),
        shortest=candidates[0],
        observerZero=next(r for r in candidates if r["site"] == 0),
    )


def report():
    data, solo = (
        archive(DATA / "reserve-trials.json.gz"),
        archive(DATA / "isolated-trials.json.gz"),
    )
    raw = data["cases"]["15"]
    _, eligible = tickets.source_windows(solo)
    info = tickets.investigate(raw, eligible[15], solo["trials"][14], data["sink"])
    expected = json.loads((DATA / "reserve-readings.json").read_bytes())["cases"]["15"]
    assert json.loads(json.dumps(info)) == expected
    end = tuple(info["arms"]["funded"]["returnReceipt"]["ticket"]) + (1,)
    available = {
        mode: concatenate(raw["prefix"], raw["arms"][mode])
        for mode in ("withheld", "funded")
    }
    start = source_ticket(available["withheld"]["0"], info["issueAt0"])
    core, _, height = interval(available["withheld"], data["sink"], start, end)
    assert len(core) == height == 2 * info["expectedLegs"]
    probe = {e[:3] for e in core[::2]}
    assert len(probe) == info["expectedLegs"]
    # Independent funding trace from 19. Unattributable legs cannot qualify as signals.
    ref = tickets.follow(
        dict(local=raw["arms"]["funded"], grants=[8, 19]), data["sink"], 19
    )
    assert ref["end"] == "collection"
    signal = {tuple(leg["issue"]["ticket"]) for leg in ref["route"]}

    arms = {}
    for arm, books in available.items():
        order, ancestors, _ = interval(books, data["sink"], start, end)
        strict, denom = strict_coordinates(core, order, ancestors)
        tracks = station_tracks(books, strict)
        allowed = adjacent_axes(strict)
        extras = set(allowed) - probe
        assert not (extras - signal)
        assert all(
            e[3] == i % 2 and strict[e] == (i * denom, i * denom)
            for i, e in enumerate(core)
        )
        if arm == "funded":
            first = ref["route"][
                : info["arms"]["funded"]["referenceTransfersToFirstHome"]
            ]
            assert extras == {tuple(leg["issue"]["ticket"]) for leg in first}
        else:
            assert not extras
        # All complete ticket intervals have no interior *recorded* event.
        indices = {e: i for i, e in enumerate(order)}
        for ticket in allowed:
            i, j = (indices[ticket + (k,)] for k in (0, 1))
            assert ancestors[j] & (1 << i)
            remaining = ancestors[j] ^ (1 << i)
            # Only later indices can be in the strict future of i.
            remaining >>= i + 1
            while remaining:
                bit = remaining & -remaining
                k = i + bit.bit_length()
                assert not ancestors[k] & (1 << i)
                remaining ^= bit
        points_by_model = {}
        answers = {}
        for model, nulls in (("timelikeProbe", extras), ("nullRelays", set(allowed))):
            coords, axes = tie_at_receipt(strict, nulls, allowed)
            tests = check_minkowski(coords, order, ancestors, axes, tracks)
            checks = bound(
                dict(points=coords, denominator=denom, tracks=tracks, axes=axes)
            )
            positive = 0
            for ticket in probe:
                a, b = (coords[ticket + (k,)] for k in (0, 1))
                du, dv = b[0] - a[0], b[1] - a[1]
                assert max(du, dv) > 0 and min(du, dv) >= 0
                if model == "timelikeProbe":
                    assert du == dv == denom
                positive += du * dv > 0
            assert positive == (len(probe) if model == "timelikeProbe" else 0)
            assert all(
                coords[b][j] > coords[a][j]
                for a, b in pairwise(core[1::2])
                for j in (0, 1)
            )
            answers[model] = dict(
                **tests, timelikeProbeTransfers=positive, clocks=checks
            )
            points_by_model[model] = coords
        m, n = points_by_model.values()
        fixed = {e for e in order if m[e] == n[e]}
        assert set(order) - fixed == {e for e in core if e[-1] == 0}
        assert all(m[e][0] == m[e][1] == n[e][0] == n[e][1] for e in core[1::2])
        # At each recorded probe receipt the next stage is rebuilt from an identified local payment.
        # Moving the original issues changes their relationship to the receipts in both charts.
        arms[arm] = dict(
            endpoints=len(order),
            unorderedPairs=len(order) * (len(order) - 1) // 2
            - sum(a.bit_count() for a in ancestors),
            stations=len(tracks),
            coreReceipts=len(core) // 2,
            fullProbeAndControlSignalTickets=len(allowed),
            independentCompleteSignalTickets=len(extras),
            endpointsWithFixedCoordinates=len(fixed),
            incompleteIntervalEndpoints=len(order) - 2 * len(allowed),
            nativeClockBracket=clock_brackets(
                books, core, order, ancestors, tracks, extras
            ),
            models=answers,
        )
    ratios = [
        Fraction(row["clocks"]["maxSquaredRatio"])
        for arm in arms.values()
        for row in arm["models"].values()
    ]
    ratio = max(ratios)
    scale = 1 + isqrt(ratio.numerator // ratio.denominator)
    assert scale**2 > ratio
    last = scale * max(
        Fraction(row["clocks"]["maxTime"])
        for arm in arms.values()
        for row in arm["models"].values()
    )
    lam = Fraction(12 * 22, 7) / (20 * 4**202 * Fraction(1631, 1000))
    assert 4 * lam * last**2 < 1
    return dict(
        inputSHA256={
            name: sha256(p.read_bytes()).hexdigest()
            for name, p in zip(
                json.loads((DATA / "metric.json").read_bytes())["inputSHA256"],
                (
                    DATA / "reserve-trials.json.gz",
                    DATA / "isolated-trials.json.gz",
                    DATA / "reserve-readings.json",
                ),
                strict=True,
            )
        },
        root=data["root"],
        bounds=[start, end],
        originalIssueCredit=info["issueAt0"],
        referenceAt0=info["arms"]["funded"]["extraHomeReceipts"][0],
        originalAt0={k: info["arms"][k]["returnReceipt"] for k in arms},
        controlMix=info["arms"]["mixed"],
        commonScale=scale,
        largestCoordinateTime=str(last),
        arms=arms,
    )
