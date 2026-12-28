"""Independently bound the endpoint time separation with the whole admitted causal diamond."""

from collections import defaultdict
from graphlib import TopologicalSorter


def all_clock_edges(tracks, raw, sink, geometry):
    result = {}
    for mode in ("withheld", "funded"):
        b = geometry.concatenate(raw["prefix"], raw["arms"][mode])
        first = tracks[mode][0]
        last = tracks[mode][-1]
        source = (first["issuer"], first["side"], first["ordinal"], 0)
        target = (last["issuer"], last["side"], last["ordinal"], 1)
        before, after = geometry.decode(b, sink)
        events = geometry.reachable(after, source) & geometry.reachable(before, target)
        order = list(
            TopologicalSorter(
                {e: [p for p in before[e] if p in events] for e in sorted(events)}
            ).static_order()
        )
        # Distinct matched endpoint records. Station ordering and transfer give zero-cost edges.
        # A full measured tick runs between two consecutive receipts on the same timeline.
        prev_receipt = {}
        length = {}
        maxstation = defaultdict(int)
        for e in order:
            plen = max([0] + [length[p] for p in before[e] if p in events])
            if e[-1] == 1:
                u, side, _, _ = e
                home = b[str(u)]["near"][side]
                if home in prev_receipt:
                    p = prev_receipt[home]
                    plen = max(plen, length[p] + 1)
                    maxstation[home] += 1
                prev_receipt[home] = e
            length[e] = plen
        aba = b["0"]
        current = aba["credit"]
        entry = current + aba["debit"]
        side_counts = list(aba["sent"])
        latest = None
        previous = release = None
        for w in bytes.fromhex(aba["words"]):
            entry += 1
            code = w & 7
            if code >= 3:
                current += 1
                latest = dict(entry=entry, credit=current)
            else:
                side_counts[code] += 1
                if (0, code, side_counts[code], 0) == source:
                    release = dict(entry=entry, credit=current)
                    previous = latest
        assert release and previous and previous["credit"] == release["credit"]
        upper = last["credit"] - previous["credit"]
        assert upper > 0 and length[target] > upper
        result[mode] = dict(
            allCausalRecords=len(events),
            cumulativeCompleteTicks=sum(maxstation.values()),
            fullClockEdgeLower=length[target],
            AdaPriorReceipt=previous,
            AdaIssue=release,
            AdaReturn=last,
            AdaElapsedUpperInLocalUnits=upper,
        )
    return result
