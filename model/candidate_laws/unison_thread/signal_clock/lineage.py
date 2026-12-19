"""Which hand or signed deviation can be followed from the two clocks?

Only the delivered Thread words, slot identities and sign readings enter.
An optional path checks both deliveries and the local terminal receipt chains.
"""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ..clock_past import certify
from ..clock_past.fresh import packet
from ..receipt_ring import read as terminal

HOMES = (0, 1279)
SWAP = (12, 28, 52, 68)
check = certify.check


def receipts(info, observed, root=None):
    folder = packet.HERE / "view"
    case = packet.settle.cases(folder, packet.BOOK)[packet.KEY]
    stamps = case["seals"]
    shared = stamps[0]["active_sha256"]
    neighbors = info["neighbors"]
    m = len(observed["sign"])
    hops = [terminal.distances(neighbors, h) for h in HOMES]
    distance = hops[0][HOMES[1]]
    check(distance == hops[1][HOMES[0]] and distance > 1, "clock addresses")
    for graph, stamp in zip(hops, stamps, strict=True):
        check(
            m + max(graph.values()) == stamp["last_receipt"] == stamp["seal"] - 1,
            "last receipt",
        )
    if root is not None:
        dest = root / packet.KEY
        check(
            packet.digest(root / "manifest.json")
            == packet.digest(folder / "manifest.json"),
            "wrong manifest",
        )
        check(
            all(packet.digest(dest / k) == v for k, v in case["files"].items()),
            "wrong archive",
        )
        log = json.loads((dest / "home.json").read_bytes())
        with np.load(dest / "pass.npz") as a, np.load(dest / "versions.npz") as b:
            sample = log, dict(a), dict(b)
        packet.law.audit(*sample)
        packets = list(terminal.observer.packets(*sample))
        for h, ref in zip(HOMES, stamps, strict=True):
            header, tape, sign, receipt = packet.law.deliver(*sample, h)
            check(receipt == ref and h == receipt["receiver"], "receiver")
            check(all(header[k] == v for k, v in info.items()), "chart")
            np.testing.assert_array_equal(
                packet.order.sphere._codes(header)
                .reshape(len(neighbors), m, 3)
                .transpose(1, 0, 2),
                observed["words"],
            )
            np.testing.assert_array_equal(tape["lab"], observed["labels"])
            np.testing.assert_array_equal(sign, observed["sign"])
            result = terminal.arrivals(sample, packets, h, HOMES, shared)
            check(
                result["arrivals"] == [m if x == h else m + distance for x in HOMES],
                "arrival",
            )
    return dict(
        key=packet.KEY,
        manifest=packet.digest(folder / "manifest.json"),
        active_sha256=shared,
        active=m,
        receivers=stamps,
        hops=distance,
        terminal_arrival=m + distance,
    )


def trace(t, start, words, mates, signs):
    """Follow the hand strictly after close t, including t=0 for controls.

    Crossing rows are [write, from, slot, outgoing word, to, reverse slot].
    The two sides of a matched transfer advance *once*, not twice.
    """
    h = start
    load = int(words[t - 1, h, 2] // 3 % 3 if t else words[0, h, 0] // 27)
    hops, visits, cut, release = [], [], None, None
    for a in range(t, len(words)):
        j = 0
        while j < 3:
            v = int(words[a, h, j])
            dest, k = divmod(int(mates[a, h, j]), 3)
            visits.append((a + 1, h, j, v, dest, k))
            if load != 1 and cut is None and v in (0, 80, 22, 58):
                cut = dict(
                    kind="like" if v in (0, 80) else "cancellation",
                    at=visits[-1],
                    hops=len(hops),
                )
            if v in SWAP:
                hops.append(visits[-1])
                h, j = dest, k
            j += 1
        if signs[a, h]:
            release = (a + 1, h, int(signs[a, h]))
            break
    if load != 1 and cut is None:
        cut = dict(kind="consent", at=None, hops=len(hops))
    return dict(load=load, visits=visits, hops=hops, release=release, final=h, cut=cut)


def previous_reset(t, h, words, mates, signs):
    """Reverse the permutation ending at a recorded sign, stopping before reset."""
    check(signs[t - 1, h] != 0, "no read")
    for a in reversed(range(t)):
        j = 2
        while j >= 0:
            if words[a, h, j] in SWAP:
                h, j = divmod(int(mates[a, h, j]), 3)
            j -= 1
        if not a or signs[a - 1, h]:
            return (a, h, int(signs[a - 1, h]) if a else 0)


def clocks(mates):
    points = [(t, h) for h in HOMES for t in range(1, len(mates) + 1)]
    slots = [(t, h, k) for t, h in points for k in range(3)]
    return certify.successors(mates, points + slots)


def exposure(t, h, g, graph, sign):
    """Earliest target appointment, containing close and first sharp close."""
    future = graph[(t, h)][1]
    for u in range(t + 1, len(sign) + 1):
        if future & graph[(u, g)][0]:
            k = next(k for k in range(3) if future & graph[(u, g, k)][0])
            sharp = np.flatnonzero(sign[u - 1 :, g])
            return (u, k), u + int(sharp[0]) if len(sharp) else None
    return None, None


def summarize(path):
    hops = path["hops"]
    raw = json.dumps(path["visits"], separators=(",", ":")).encode()
    return dict(
        start_load=path["load"],
        crossings=len(hops),
        first=hops[:2],
        last=hops[-2:] if len(hops) > 2 else [],
        contacts=len(path["visits"]),
        contacts_sha256=sha256(raw).hexdigest(),
        first_sign=path["release"],
        load_identity_end=path["cut"],
    )


def census(h, g, paths, sign, trace_from, graph):
    """Count all source closes. Overlapping traces are not independent trials."""
    ends, source, reset = Counter(), Counter(), []
    pairs, material, returns = [], {}, {}
    visits, crossings, opp, sharp = 0, 0, 0, 0
    digest = sha256()
    for t, p in enumerate(paths, 1):
        d = p["hops"]
        release = p["release"]
        source[p["load"]] += 1
        ends["read" if release else "to_consent"] += 1
        visits += int(any(r[4] == g for r in p["visits"]))
        crossings += int(any(r[4] == g for r in d))
        first, marked = exposure(t, h, g, graph, sign)
        opp += int(first is not None)
        sharp += int(marked is not None)
        digest.update(
            (json.dumps([t, p, first, marked], separators=(",", ":")) + "\n").encode()
        )
        if sign[t - 1, h]:
            reset.append([t, int(sign[t - 1, h]), release, len(d)])
            if release and release[1] != h:
                reply = trace_from(*release[:2])
                if reply["release"] and reply["release"][1] == h:
                    pairs.append(
                        [t, *release, *reply["release"], len(d), len(reply["hops"])]
                    )
        if p["load"] != 1:
            cut = p["cut"]
            chain = d[: cut["hops"]]
            if not chain:
                continue
            # Adjacent closes can identify one and the same departure.
            a = chain[0]
            if a not in material:
                material[a] = dict(sources=[], departure=a, end=cut)
            material[a]["sources"].append(t)
            for j, r in enumerate(chain):
                if r[4] == h:
                    returns[a] = dict(departure=a, arrival=r, crossings=j + 1)
                    break
    return dict(
        source=h,
        opposite=g,
        initial_loads=source,
        hand_ends=ends,
        reachable_opposite=opp,
        reachable_opposite_sharp=sharp,
        touches_opposite=visits,
        crosses_to_opposite=crossings,
        reset_sources=reset,
        reset_pairs=pairs,
        material_departures=list(material.values()),
        material_returns=list(returns.values()),
        all_traces_sha256=digest.hexdigest(),
    )


def report(root=None):
    info, data = packet.load()
    words, sign = data["words"], data["sign"]
    mates = certify.mates(data["labels"], words, sign)
    seals = receipts(info, data, root)
    distance = seals["hops"]
    graph = clocks(mates)

    def follow(t, h):
        return trace(t, h, words, mates, sign)

    def origin(t, h):
        if not sign[t - 1, h]:
            return None
        past = previous_reset(t, h, words, mates, sign)
        check(
            follow(*past[:2])["release"] == (t, h, int(sign[t - 1, h])),
            "inconsistent release",
        )
        return past

    studies = []
    all_paths = {h: [follow(t, h) for t in range(1, len(sign) + 1)] for h in HOMES}
    clock = json.loads((packet.HERE / "four.json").read_bytes())
    for pair in clock["pairs"]:
        t, h = pair["first"]
        u, g = pair["second"]
        p = all_paths[h][t - 1]
        first, marked = exposure(t, h, g, graph, sign)
        hit = bool(graph[(t, h)][1] & graph[(u, g)][0])
        opening = words[t, h]
        j = next((k for k, v in enumerate(opening) if int(v) in SWAP), 0)
        other, slot = divmod(int(mates[t, h, j]), 3)
        values = [int(sign[t - 1, h]), int(sign[u - 1, g])]
        check(hit == pair["forward"] and values == pair["signs"], "clock witness")
        studies.append(
            dict(
                source=[t, h],
                target=[u, g],
                signs=values,
                proposed_slot=[t + 1, h, j, int(opening[j]), other, slot],
                target_previous_reset=origin(u, g),
                opportunity=hit,
                first_slot=first,
                first_remote_sign_after_opportunity=marked,
                first_remote_polarity=int(sign[marked - 1, g]) if marked else None,
                first_remote_reset=origin(marked, g) if marked else None,
                prefix_dependency=t + distance if t + distance <= len(sign) else None,
                **summarize(p),
            )
        )
    scans = [
        census(h, g, all_paths[h], sign, follow, graph) for h, g in (HOMES, HOMES[::-1])
    ]
    return dict(receipt=seals, six=studies, all_closes=scans)


if __name__ == "__main__":
    print(
        json.dumps(report(Path(sys.argv[1]) if len(sys.argv) > 1 else None), indent=1)
    )
