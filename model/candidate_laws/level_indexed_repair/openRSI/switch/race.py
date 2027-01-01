"""Reconstruct the registered reports at pair 21, then price three ordinary echoes."""
from collections import Counter, defaultdict
from pathlib import Path
from gzip import decompress
from hashlib import sha256
import json
from runpy import run_path

LAW = Path(__file__).resolve().parents[2]
RACE = LAW / ("experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/"
              "free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/"
              "signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/"
              "work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/race")
R = run_path(str(RACE / "read.py"))
F = R["F"]
tick, journal = R["tick"], R["journal"]
edges, turns = R["edges"], R["triples"]


def at_cut(row, h):
    return tick(journal(row, h)[row["cuts"][str(h)]])


def history():
    openings = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])
    trains = F["R"]["load"](F["OLD"] / "books.json.gz")["pairs"]
    for label, panel in openings.items():
        roster = {int(k): v for k, v in panel["roster"].items()}
        flights = [F["R"]["route"](shot["grant"][0], shot["books"], roster, panel["sink"])[0]
                   for shot in trains[label]["train"]["shots"][:40]]
        yield label, flights, panel, roster


def known(path, after, source, reader, at):
    """An absent entry means the unobserved initial maximum can still matter."""
    c = at - sum(p[1:].count(source) for p in path)
    assert c > 0
    news = {source: c}
    reports = []
    for stage, arrows in enumerate((path, after)):
        for p in arrows:
            for u, v in zip(p, p[1:]):
                if v == source:
                    c += 1
                    news[v] = c
                elif u in news:
                    news[v] = max(news[u], news.get(v, 0))
                if stage and v == reader:
                    reports.append(news.get(v))
        if stage == 0:
            assert c == at
    return reports


def code(words, roster):
    """Ordinary signed payments only. Discard phase breaks, grants and launch labels."""
    def book(h):
        raw = bytes.fromhex("".join(word.get(str(h), "") for word in words))
        return [(1 if op >= 3 else -1)*roster[h][op >= 3][op % 3] for op in raw]

    b = book(52)
    j = next(i for i, v in enumerate(b) if v > 0)
    assert b[j] in (33, 35) and b[j+1] in (-33, -79)
    incoming, outgoing = int(b[j] == 33), int(b[j+1] == -33)
    c = book(33)
    if incoming:
        i = c.index(-52)
        assert i and c[i-1] in (16, -54)
        t = c[i-1]
    else:
        t = c[0]
        assert t in (-54, 16, 52)
    return incoming, outgoing, t


def prior_bit(row):
    # Both measurements precede the intervention. Either can be used on this archive.
    paid = [e for e in journal(row, 7) if e["kind"] == "debit"
            and e["peer"] == journal(row, 16)[0]["owner"] and e["contact"][2] == 53]
    sent, = paid
    e, = [e for e in journal(row, 9) if e["kind"] == "credit" and tick(e) == 75]
    assert sent["version"] <= row["cuts"]["7"] and e["version"] <= row["cuts"]["9"]
    z = int(e["peer"] != journal(row, 18)[0]["owner"])
    assert tick(sent) == 138+z
    return z


def prefix(book):
    i, = [i for i, e in enumerate(book) if e["kind"] == "credit" and tick(e) == 66]
    assert book[i+1]["kind"] == "debit"
    return book[:i+2]


def compact(h, z):
    """A ternary answer conditional on the two door readings, assembled across observers."""
    i, o, t = h
    if not i:
        return (-54, 16, 52).index(t) if o else z
    return 0 if (t == 16) == bool(o) else 1+z


def target(paths, direct):
    return [u for p in paths for u in R["entry"](p)], direct


def echoes(paths):
    a, b = (paths[f"21-{u}-1"][1] for u in (33, 52))
    assert a[6:8] == b[80:82] == [7, 18] and a[50:52] == b[44:46] == [9, 18]
    assert a[82] == b[82] == 7 and a[52] == b[52] == 9
    prices = {(33, 52, 33): 74, (9, 18, 9): 6, (7, 18, 7): 80}

    def duration(p):
        return len(p)-1 + sum(n*prices.get(t, 0) for t, n in turns(p).items())

    def balance(short, long, turn, extra, total):
        assert edges(short) <= edges(long) and (edges(long)-edges(short)).total() == extra
        assert turns(short)-turns(long) == Counter({turn: 1})
        assert duration(short) == duration(long) == total
        return turns(long)-turns(short)

    balance(a[:7], b[:81], (33, 52, 33), 74, 80)
    balance(a[50:53], b[44:53], (9, 18, 9), 6, 8)
    surplus = balance(b[80:83], a[6:83], (7, 18, 7), 74, 82)
    assert surplus[9, 18, 9] == 1
    # Gap from earlier issue to later issue, including the wait before the latter.
    for p, i, j, n in ((a, 6, 50, 44), (b, 44, 80, 36)):
        assert duration(p[i:j+2])-1 == n


def check(data, routes):
    raw = decompress((RACE / "substitute.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "0e606f907a95ec9e771a48d6ef013f69643024972c0596ee0077bf477a0c507c"
    substitute = json.loads(raw)
    totals, missing = Counter(), Counter()
    seen, books, prefixes, decoded = {}, {}, {}, {}
    classes, reports = defaultdict(set), defaultdict(set)
    for label, flights, panel, roster in history():
        rows, journeys = data[label], routes[label]
        echoes(journeys)
        sample = rows["21-33-1"]
        z = prior_bit(sample)
        assert z == int(label == "4,1,1,0,0")

        def verify(paths, source, reader, values, group):
            at = at_cut(sample, source)
            assert known(flights[-4:], paths, source, reader, at) == values
            less = known(flights[-3:], paths, source, reader, at)
            assert all(m is None or m == v for m, v in zip(less, values, strict=True))
            missing[group, source, reader] += less.count(None)
            totals[group] += len(values)
            return less

        for name, row in rows.items():
            if at_cut(row, 18) != 103:
                continue
            assert prior_bit(row) == z
            h = code(row["words"], roster)
            i, o, t = h
            paths = journeys[name]
            assert all(at_cut(row, v) == at_cut(sample, v) for v in (7, 16, 18, 33, 52))
            for home in (16, 33, 52):
                j = journal(row, home)
                assert books.setdefault((h, home), j) == j
            p = prefix(journal(row, 52))
            assert prefixes.setdefault((i, o), p) == p
            for sides in row["marks"].values():
                for who, values in sides.items():
                    reader = int(who)
                    source, = [int(s) for s in sides if s != who]
                    less = verify(paths, source, reader, values, "original")
                    if None in less:
                        assert (source, reader, less.index(None), values[0]) == (18, 33, 0, 101+z)
            direct, via = (R["stamps"](row, key, 18) for key in ("18/7", "18/33"))
            outcome = target(paths, direct) + (via,)
            all_reports = outcome, row["marks"]
            assert decoded.setdefault((i, o, compact(h, z)), all_reports) == all_reports
            assert seen.setdefault(h, outcome) == outcome
            if not i:
                assert paths[2][:5] == [20, 9, 18, 35, 52]
                assert 52 not in (paths[0][1:] + paths[1])
                assert 18 not in (paths[0]+paths[1])
            classes[i, o].add(str(outcome))
            reports[i, o].add(json.dumps(row["marks"], sort_keys=True))

        for name, row in substitute[label].items():
            donor, emitter = map(int, name.split("/"))
            paths = [F["R"]["route"](v, tape, roster, panel["sink"])[0]
                     for v, tape in zip((donor, emitter, 20), row["words"], strict=True)]
            h = code(row["words"], roster)
            i, o, t = h
            assert i and prefixes[i, o] == prefix(row["observer"])
            assert books.setdefault((h, "sub"), row["observer"]) == row["observer"]
            assert paths[1].index(52) < paths[1].index(18)
            assert paths[1][:4] == ([7, 16, 33, 52] if t == 16 else
                                    [33, 52, 33, 16] if o else [33, 52, 79, 108])
            assert (emitter == 7) == (t == 16)
            for who, values in row["reports"].items():
                reader = int(who)
                less = verify(paths, 7, reader, values, "substitute" if emitter == 33 else "control")
                if None in less:
                    assert z and reader == 52 and less.index(None) == 0 and values[0] == 137
            direct = row["reports"]["18"]
            relay = row["reports"]["52"]
            if t == 16:
                assert row["words"] == rows[f"21-{donor}-1"]["words"] and relay[0] == 140
                assert target(paths, direct) == seen[h][:2]
            else:
                assert t == -54 and relay[0] == 137
                assert target(paths, direct) == ([9, 35, 9, 7], [139, 139, 139, 142])
                if o:
                    assert paths[1][:8] == [33, 52, 33, 16, 33, 54, 33, 52]
                    assert relay[1] == 138+z
                    early = [paths[0], paths[1][:8]]
                    assert known(flights[-4:], early, 7, 16, 140) == [138+z]
                    assert known(flights[-4:], early, 7, 33, 140) == [137, 138+z, 138+z]
                    assert known(flights[-4:], early, 7, 52, 140) == [137, 138+z]
            outcome = target(paths, direct)
            assert seen.setdefault((h, "sub"), outcome) == outcome
            assert seen.setdefault((h, z, "reports"), row["reports"]) == row["reports"]
            if t == -54:
                pair = outcome, row["reports"]
                assert decoded.setdefault((i, o, compact(h, z)), pair) == pair
    regular = [9, 35, 9, 7]
    flat = [139, 139, 139, 142]
    assert seen[0, 1, -54] == (regular, flat, [82, 83, 83, 84])
    assert seen[0, 1, 16] == (regular, [139, 140, 140, 141], [82, 84, 84, 84])
    assert seen[0, 1, 52] == ([9], [139], [82])
    assert seen[0, 0, 52] == (regular, flat, [82, 83, 83, 85])
    assert seen[1, 1, 16] == ([7, 9, 35, 9], [141]*4, [84]*4)
    assert seen[1, 0, 16] == ([9, 35, 7, 9], [140, 140, 141, 141], [84, 84, 85, 85])
    assert totals == Counter(original=276, substitute=54, control=51)
    assert len(decoded) == 11 and all(0 <= t < 3 for i, o, t in decoded)
    assert len(classes[0, 1]) == len(reports[0, 1]) == 3
    assert len(reports[1, 0]) == len(reports[0, 0]) == 2
    assert +missing == Counter({("original", 18, 33): 6, ("substitute", 7, 52): 2})
    for h in sorted(classes):
        print("52 doors", h, "distinct original outcomes at 18", len(classes[h]),
              "complete report sets", len(reports[h]))
    print("Reports fixed from four prior releases", dict(totals))
    print("Undetermined from three", dict(+missing))
    print("Echo durations", (80, 82, 8), "minimum waits", (74, 80, 6))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    R["main"](check)
    run_path(str(RACE / "durations.py"))["check"]()
    run_path(str(RACE / "bracket.py"))["check"]()
    run_path(str(RACE / "sight.py"))["check"]()
