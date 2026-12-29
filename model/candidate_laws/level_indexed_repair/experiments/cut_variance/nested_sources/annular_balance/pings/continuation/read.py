"""Continue the exact one-mobile payment rule across two separately cleared launches."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def setup(cut):
    p = cut / "nested_sources/annular_balance/pings"
    single = run_path(str(p / "read.py"))
    archive = load(p / "books.json.gz")
    old = load(cut / "books-202-1500.json.gz")
    sites = {int(h): s for h, s in old["sites"].items()}
    starts = []
    hands = []
    for m in (2, 3):
        hist = old["modes"]["location"]["runs"][str(m)]["words"]
        starts.append(single["origins"](sites, hist))
        hands.append(
            {
                h: (
                    site["hand"]
                    + sum((w & 7) < 3 for w in bytes.fromhex(hist.get(str(h), "")))
                )
                % 3
                for h, site in sites.items()
            }
        )
    doors = {
        (h, v): sites[v]["priority"].index(h)
        for h, s in sites.items()
        for v in s["near"]
        if v != old["sink"]
    }
    return old, sites, set(archive["annulus"]), hands, starts, doors, single, archive


def move(src, start, sites, doors, sink):
    hand = start.copy()
    out = defaultdict(bytearray)
    u = src
    while u != sink:
        k = hand[u]
        hand[u] = (k + 1) % 3
        v = sites[u]["near"][k]
        out[u].append((31 << 3) + k)
        if v != sink:
            out[v].append((31 << 3) + 3 + doors[u, v])
        u = v
    return {str(h): words.hex() for h, words in out.items()}, hand


def next_origins(origin, words):
    new = origin.copy()
    for k, w in words.items():
        h = int(k)
        credit, page, sent = origin[h]
        ops = [b & 7 for b in bytes.fromhex(w)]
        new[h] = (
            credit + sum(v >= 3 for v in ops),
            page + len(ops),
            [n + ops.count(i) for i, n in enumerate(sent)],
        )
    return new


def event_lookup(path):
    return {tuple(e["ticket"]): e for e in path}


def reciprocal_options(path):
    # All positively ordered later reciprocal tickets, including cases in which
    # another question or answer on this door intervenes.
    earlier = defaultdict(list)
    out = {}
    for e in path:
        u = e["payer"][0]
        v = e["to"]
        if e["receiver"] is not None:
            for before in earlier[v, u]:
                out[tuple(before["ticket"]), tuple(e["ticket"])] = (
                    e["receiver"][1] - before["payer"][1],
                    e["payer"][1] - before["receiver"][1],
                )
            earlier[u, v].append(e)
    return out


def local_readings(path, annulus):
    out = defaultdict(dict)
    for e in path:
        for col in ("payer", "receiver"):
            entry = e[col]
            if entry and entry[0] in annulus:
                out[entry[0]][(tuple(e["ticket"]), col)] = entry
    return out


def local_compare(a, b):
    dated = []
    intervals = []
    for h in sorted(a.keys() & b.keys()):
        shared = sorted(a[h].keys() & b[h].keys(), key=lambda k: a[h][k][2])
        for j, k in enumerate(shared):
            x, y = a[h][k], b[h][k]
            if x[1] != y[1]:
                dated.append(dict(home=h, ticket=k, dated=[x, y]))
            for i in shared[:j]:
                u, v = a[h][i], b[h][i]
                if v[2] < y[2] and x[1] - u[1] != y[1] - v[1]:
                    intervals.append(
                        dict(home=h, first=i, last=k, dates2=[u, x], dates3=[v, y])
                    )
    return dated, intervals


def timing(answers, other):
    pairs = []
    for key in answers.keys() & other.keys():
        if answers[key] != other[key]:
            pairs.append(
                dict(
                    request=key[0],
                    reply=key[1],
                    interval2=answers[key],
                    interval3=other[key],
                )
            )
    return sorted(pairs, key=lambda v: (v["request"], v["reply"]))


def read(cut):
    old, sites, annulus, hands, starts, doors, single, archive = setup(cut)
    sink = old["sink"]
    rimkit = run_path(str(cut / "nested_sources/read.py"))
    rings = list(rimkit["rims"](sites, sink))
    inside = rings[3][0]
    outside = set(sites) - rings[5][0]
    masks = (2, 3)
    table = {}
    n = Counter()
    samples = {}
    examples = {}
    native = load(HERE / "native-books.json.gz")
    checked = set()
    interval_homes = Counter()
    for u in sorted(annulus):
        fst = [move(u, h, sites, doors, sink) for h in hands]
        assert fst[0][0] == fst[1][0]
        assert all(
            w == archive["arms"][str(m)][str(u)] for m, (w, _) in zip(masks, fst)
        )
        after = [next_origins(o, w) for o, (w, _) in zip(starts, fst)]
        firstcost = sum(
            sum((b & 7) < 3 for b in bytes.fromhex(t)) for t in fst[0][0].values()
        )
        for v in sorted(annulus):
            traces = [move(v, h, sites, doors, sink)[0] for _, h in fst]
            flights = [
                single["flight"](v, w, sites, sink, o) for w, o in zip(traces, after)
            ]
            assert all(q[0]["payer"][0] == v for q in flights)
            a, b = traces
            changed = {int(h) for h in a.keys() | b.keys() if a.get(h) != b.get(h)}
            changing = bool(changed)
            intercepted = any(e["payer"][0] == 0 for e in flights[0])
            assert intercepted == changing
            diffann = changed & annulus
            if changing or (u, v) == (59, 73):
                raw = native[str(u)]
                assert raw["first"] == fst[0][0]
                assert all(
                    w == raw["second"][str(v)][str(m)] for w, m in zip(traces, masks)
                )
                checked.add((u, v))
            more = [[], []]
            for h in sorted(diffann):
                x, y = (t.get(str(h), "") for t in traces)
                assert x.startswith(y) or y.startswith(x)
                more[int(len(y) > len(x))].append(h)
            two_positive = all(more)
            n["twoPositiveAnnularWitnesses"] += two_positive
            n["annularExtensionsOnlyOnMask3"] += bool(more[1] and not more[0])
            n["annularExtensionsOnlyOnMask2"] += bool(more[0] and not more[1])
            e0, e1 = map(single["bilateral"], flights)
            n["sharedPairs"] += len(e0.keys() & e1.keys())
            time = timing(e0, e1)
            for row in time:
                for j, party in enumerate(("request", "reply")):
                    if row["interval2"][j] != row["interval3"][j]:
                        interval_homes[row[party][0]] += 1
            if changing:
                r0, r1 = map(reciprocal_options, flights)
                all_diff = timing(r0, r1)
                wide_ann = [
                    r
                    for r in all_diff
                    if (
                        r["interval2"][0] != r["interval3"][0]
                        and r["request"][0] in annulus
                    )
                    or (
                        r["interval2"][1] != r["interval3"][1]
                        and r["reply"][0] in annulus
                    )
                ]
                dat, inter = local_compare(
                    *(local_readings(q, annulus) for q in flights)
                )
            else:
                wide_ann, dat, inter = [], [], []
            n["anyLaterSharedResponseDiffersAtAnnulus"] += bool(wide_ann)
            n["matchedLocalDateChangesAtAnnulus"] += bool(dat)
            n["matchedLocalIntervalChangesAtAnnulus"] += bool(inter)
            n["shiftedLocalDatesAtAnnulus"] += len(dat)
            n["shiftedLocalIntervalsAtAnnulus"] += len(inter)
            timeann = [
                r
                for r in time
                if (
                    r["interval2"][0] != r["interval3"][0]
                    and r["request"][0] in annulus
                )
                or (r["interval2"][1] != r["interval3"][1] and r["reply"][0] in annulus)
            ]
            timelaunch = [
                r
                for r in timeann
                if (r["request"][0] == v and r["interval2"][0] != r["interval3"][0])
                or (r["reply"][0] == v and r["interval2"][1] != r["interval3"][1])
            ]
            sender = v in changed
            for k, yes in [
                ("cases", True),
                ("differentRoutes", changing),
                ("annularObserver", bool(diffann)),
                ("launcher", sender),
                ("trialsWithChangedMatchedInterval", bool(time)),
                ("annularInterval", bool(timeann)),
                ("launcherInterval", bool(timelaunch)),
                ("allChangesInside3", changing and changed <= inside),
                ("outsideAlsoChanges", bool(changed & outside)),
                ("noAnnularBookChanges", changing and not diffann),
                ("reachesHome3", any(e["payer"][0] == 3 for e in flights[0])),
            ]:
                n[k] += yes
            key = f"{u}/{v}"
            table[key] = dict(
                secondIssues=list(map(len, flights)),
                differentRoutes=changing,
                differentAnnularBooks=sorted(diffann),
                launcherReceipts=[sum(e["to"] == v for e in q) for q in flights],
                sharedPairs=len(e0.keys() & e1.keys()),
                changedIntervals=len(time),
                changedAnnularIntervals=len(timeann),
            )
            if not changing:
                # Absolute date differences at 3 can survive even when no working word changes.
                if flights[0] != flights[1]:
                    n["equalPathsDifferentAbsolute"] += 1
            for label, yes in [
                ("common", not changing),
                ("interiorOnly", changing and changed <= inside),
                ("annularOnlyWitness", bool(diffann) and not sender),
                ("sender", sender),
                ("complementaryReceipts", two_positive),
                ("sharedInterval", bool(time)),
                ("annularInterval", bool(timeann)),
                ("senderInterval", bool(timelaunch)),
                ("anyLaterAnnularEcho", bool(wide_ann)),
                ("datedAnnularMarker", bool(dat)),
                ("localAnnularInterval", bool(inter)),
            ]:
                if not yes:
                    continue
                rank = (firstcost + max(map(len, flights)), u, v)
                if label not in samples or rank < samples[label]:
                    samples[label] = rank
                    examples[label] = dict(
                        first=u,
                        second=v,
                        rank=rank,
                        changedHomes=sorted(changed),
                        relativeWaits=timelaunch or timeann or wide_ann or time,
                        datedAnnularMarker=dat[:1],
                        localAnnularInterval=inter[:1],
                        caller=[single["returns"](v, q) for q in flights],
                    )
                    if two_positive:
                        marked = []
                        for i, roster in enumerate(more):
                            eligible = [e for e in flights[i] if e["to"] in roster]
                            common = {tuple(e["ticket"]) for e in flights[1 - i]}
                            unique = [
                                e for e in eligible if tuple(e["ticket"]) not in common
                            ]
                            assert unique
                            marked.append(
                                min(unique, key=lambda e: (e["to"], e["receiver"][1]))
                            )
                        examples[label]["positiveReceipts"] = marked
                    if sender:
                        examples[label]["launcherReceived"] = [
                            [e for e in q if e["to"] == v] for q in flights
                        ]
                    if time:
                        decisive = (timelaunch or timeann or time)[0]
                        examples[label]["datedComparison"] = [
                            [
                                event_lookup(q)[tuple(decisive[t])]
                                for t in ("request", "reply")
                            ]
                            for q in flights
                        ]
            n["changedSharedPairs"] += len(time)
            n["changedSharedPairsAtAnnulus"] += len(timeann)
    # Exchanging the order of the two minimal launches preserves each site's
    # aggregate word counts on each mask, although their trial boundaries differ.
    for mask in ("2", "3"):
        totals = []
        for x, y in (("17", "34"), ("34", "17")):
            first = native[x]["first"]
            second = native[x]["second"][y][mask]
            totals.append(
                {
                    h: Counter(bytes.fromhex(first.get(h, "") + second.get(h, "")))
                    for h in first.keys() | second.keys()
                }
            )
        assert totals[0] == totals[1]
    assert interval_homes == {0: 95}
    assert len(checked) == 144
    assert checked == {
        (int(u), int(v)) for u, row in native.items() for v in row["second"]
    }
    assert (
        n["differentRoutes"] == 143
        and n["annularObserver"] == 122
        and n["launcher"] == 36
    )
    assert n["sharedPairs"] == 184614 and n["changedSharedPairs"] == 95
    assert (
        not n["anyLaterSharedResponseDiffersAtAnnulus"]
        and not n["shiftedLocalDatesAtAnnulus"]
    )
    assert n["twoPositiveAnnularWitnesses"] == 118
    return dict(
        counts=dict(n),
        changedIntervalHomes=dict(interval_homes),
        samples=examples,
        byOrderedPair=table,
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--cut", type=Path)
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Run with assertions.")
    cut = a.cut or next(p for p in HERE.parents if p.name == "cut_variance")
    res = read(cut.resolve())
    raw = json.dumps(res, sort_keys=True, separators=(",", ":"))
    dest = HERE / "readings.json.gz"
    if a.record:
        dest.write_bytes(gzip.compress(raw.encode(), mtime=0))
    assert gzip.decompress(dest.read_bytes()).decode() == raw
    print(res["counts"])
    print({k: (v["first"], v["second"]) for k, v in res["samples"].items()})
