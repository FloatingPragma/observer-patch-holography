"""Local event reader. Agreement, genealogy and kinematic tests are separate."""

from collections import Counter, defaultdict
from fractions import Fraction as Fr
from hashlib import sha256
import json
import numpy as np

from ..clock_past import certify
from ..receipt_ring.read import distances
from . import packet

H = packet.HOME
CHECK = certify.check
SEND = {12: -1, 68: 1}
RECEIVE = {28: -1, 52: 1}
DISPLAY = {30: -1, 50: 1}


def certify_pair(words):
    load = words[:, :, -1] // 3 % 3
    counts = np.column_stack([(load == v).sum(1) for v in [0, 2]])
    CHECK(np.all(np.diff(counts, axis=0) <= 0), "new extremum")
    first = np.flatnonzero((counts == 1).all(1))
    CHECK(len(first) > 0, "no unique pair")
    return int(first[0]) + 1


def local(start, word, peer, sign):
    """Pair each exit with the next incoming transfer of that sign, in slot order.

    Write labels count from one. Only this home's packet and the certified
    starting label are available. First arrivals can lack a local launch.
    """
    waiting = {}
    complete = []
    initial = []
    for i, j in np.argwhere(
        np.isin(word[start:], list(SEND) + list(RECEIVE) + list(DISPLAY))
    ):
        k = int(i) + start
        code = int(word[k, j])
        slot = [k + 1, int(j), int(peer[k, j])]
        if code in SEND:
            q = SEND[code]
            CHECK(q not in waiting, "duplicate launch")
            waiting[q] = dict(q=q, out=slot, displays=[])
        elif code in DISPLAY:
            q = DISPLAY[code]
            if q in waiting:
                waiting[q]["displays"].append(slot)
        else:
            q = RECEIVE[code]
            if q not in waiting:
                initial.append([q, *slot])
                continue
            r = waiting.pop(q)
            d = r["out"][0]
            complete.append(
                dict(
                    **r,
                    back=slot,
                    elapsed=k + 1 - d,
                    close_signs=[int(sign[d - 1]), int(sign[k])],
                )
            )
    return dict(
        returns=sorted(complete, key=lambda x: x["out"]),
        first_arrivals=initial,
        pending=list(waiting.values()),
    )


def census(t, words, peers, signs):
    counts = []
    for h in range(words.shape[1]):
        pairs = local(t, words[:, h], peers[:, h], signs[:, h])["returns"]
        counts.append([sum(x["q"] == q for x in pairs) for q in (-1, 1)])
    hist = Counter(map(min, counts))
    best = int(np.argmax(list(map(min, counts))))
    CHECK(best == H, "different selected home")
    return dict(
        both=len(counts) - hist[0],
        lesser_count_histogram={str(k): hist[k] for k in sorted(hist)},
        selected=best,
        selected_counts=counts[best],
        tied=hist[max(hist)],
    )


def walk(t, h, q, w, mate, sign):
    """Follow a unique charge by contact identity, through the inclusive last read."""
    contact_count = 0
    transfers = []
    for u in range(t, len(w)):
        j = 0
        while j < 3:
            contact_count += 1
            v = int(w[u, h, j])
            other, back = divmod(int(mate[u, h, j]), 3)
            CHECK(v // 27 == 1 + q, "loss of carrier")
            if v in (22, 58):
                CHECK(u == len(w) - 1 and sign[u, h] != 0, "wrong cancellation")
                return transfers, dict(
                    end=[u + 1, h, j, other, back],
                    sign=int(sign[u, h]),
                    contacts=contact_count,
                    moves=len(transfers),
                )
            CHECK(v in (10, 12, 68, 70), "like meeting or ambiguous charge")
            if v in SEND:
                transfers.append([u + 1, h, j, other, back])
                h, j = other, back
            j += 1
        CHECK(
            sign[u, h] == 0 and w[u, h, -1] // 3 % 3 == 1 + q,
            "reset before cancellation",
        )
    raise ValueError("missing cancellation")


def genealogy(t, words, peers, sign):
    """Use the entire delivered graph independently of local pairing."""
    mate = certify.mates(peers, words, sign)
    dist = distances(peers[0].tolist(), H)
    steps = {}
    report = []
    for q in (-1, 1):
        (start,) = np.flatnonzero(words[t - 1, :, 2] // 3 % 3 == 1 + q).tolist()
        path, end = walk(t, start, q, words, mate, sign)
        report.append(dict(q=q, start=start, **end))
        active = None
        for j, (u, x, a, y, b) in enumerate(path):
            if x == H:
                CHECK(active is None, "unexpected dispatch")
                active = j
            if y == H and active is not None:
                section = path[active : j + 1]
                stations = [row[3] for row in section]
                # Exclude the origin itself from the intermediate visits.
                CHECK(H not in stations[:-1], "missed earlier return")
                out = section[0]
                steps[q, out[0], out[2], out[3]] = dict(
                    back=[u, b, x],
                    hops=len(section),
                    radius=max(dist[h] for h in stations),
                    distinct=len(set(stations)),
                    trajectory_sha256=sha256(
                        np.array(section, dtype="<i4").tobytes()
                    ).hexdigest(),
                )
                active = None
    a, b = [x["end"] for x in report]
    CHECK(a == [b[0], b[3], b[4], b[1], b[2]], "different final events")
    return steps, report


def detour(neighbors, start, end):
    """Minimum transfers between gates via the network with H deleted."""
    if start == end:
        return 2, 1
    seen = {H, start}
    front = {start}
    moves = 2
    while front and end not in front:
        front = {h for v in front for h in neighbors[v]} - seen
        moves += 1
        seen.update(front)
    CHECK(end in front and moves >= 5, "invalid gate graph")
    return moves, 2


def reconcile(returns, paths, neighbors):
    paths = paths.copy()
    out = []
    for r in returns:
        p = paths.pop((r["q"], *r["out"]))
        CHECK(p["back"] == r["back"], "different first arrival")
        m, d = detour(neighbors, r["out"][2], r["back"][2])
        CHECK(p["hops"] >= m and p["radius"] >= d, "shortcut")
        out.append(
            dict(
                **r,
                minimum_transfers=m,
                minimum_radius=d,
                **{k: v for k, v in p.items() if k != "back"},
            )
        )
    CHECK(not paths, "unpaired paths")
    return out


def intervals(returns):
    def by_gate(charged):
        buckets = defaultdict(list)
        for r in returns:
            key = (r["out"][2], r["back"][2])
            if charged:
                key = (r["q"], *key)
            buckets[key].append(r["elapsed"])
        return [
            dict(
                gates=list(key), labels=xs, error=max(0.0, (max(xs) - min(xs)) / 2 - 1)
            )
            for key, xs in sorted(buckets.items())
            if len(xs) > 1
        ]

    points = [(r["elapsed"], r["hops"]) for r in returns]
    eps = max(
        [Fr(0)] + [Fr(m * d - n * u, n + m) - 1 for d, n in points for u, m in points]
    )
    ceiling = min(Fr(d + 1, n) for d, n in points)
    floor = max(Fr(d - 1, n) for d, n in points)
    best = min(Fr(d + 1 + eps, n) for d, n in points)
    CHECK(all(abs(best * n - d) <= 1 + eps for d, n in points), "bad slack")
    wait = max([Fr(0)] + [d - 1 - n * ceiling for d, n in points])
    return dict(
        pooled=by_gate(False),
        signed=by_gate(True),
        lower=str(floor),
        upper=str(ceiling),
        extra_error=str(eps),
        attaining_period=str(best),
        extra_wait=str(wait),
    )


def before(one, words, peers, t):
    """Find the actual fate of two earlier departures before using local pairing."""
    r = local(0, **one)["returns"]
    examples = []
    for launch in (9, 26):
        (row,) = [a for a in r if a["out"][0] == launch]
        d, j, h = row["out"]
        CHECK(
            d < t and row["q"] == -1 and words[d - 1, H, j] == 12, "different control"
        )
        at = int(np.flatnonzero(peers[d - 1, h] == H)[0]) + 1
        end = None
        for u in range(d - 1, t):
            while at < 3:
                slot = int(peers[u, h, at])
                w = int(words[u, h, at])
                CHECK(w in [0, 10, 12, 22], "changed load")
                if w in (0, 22) or (w == 12 and slot == H):
                    end = [u + 1, h, at, slot, w]
                    break
                if w == 12:
                    at = int(np.flatnonzero(peers[u, slot] == h)[0])
                    h = slot
                at += 1
            if end:
                break
            at = 0
        CHECK(end is not None, "unfinished control")
        examples.append(dict(out=row["out"], next_in=row["back"], actual=end))
    return examples


def report():
    one, w, lab, y = packet.load()
    t = certify_pair(w)
    choice = census(t, w, lab, y)
    observed = local(t, **one)
    paths, final = genealogy(t, w, lab, y)
    rows = reconcile(observed.pop("returns"), paths, lab[0].tolist())
    return dict(
        receipt=packet.digest(packet.VIEW / "receipt.json"),
        first=t,
        census=choice,
        controls=before(one, w, lab, t),
        **observed,
        returns=rows,
        terminals=final,
        intervals=intervals(rows),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
