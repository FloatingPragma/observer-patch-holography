"""Read local inlet groups and trace the physical support of the two releases."""

from bisect import bisect_left
from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE.parent / "support/geometry.py"))
CENTRE = G["CENTRE"]
RING = (62832, 62839, 62836, 62795, 62798, 62793)


def digest(rows):
    h = sha256()
    n = 0
    for row in rows:
        h.update(json.dumps(row, separators=(",", ":")).encode() + b"\n")
        n += 1
    return [n, h.hexdigest()]


def expected(stripe):
    dist = G["REGION"](CENTRE, 66)
    coords, offsets = {CENTRE: (0, 0)}, {CENTRE: 0}
    for h, d in sorted(dist.items(), key=lambda it: it[1]):
        if d >= min(66, stripe):
            continue
        for door in range(3):
            peer, back = G["GRID"]["door"](202, 2 * h, door)
            side = (offsets[h] + door) % 3
            point = G["LAB"]["add"](coords[h], G["LAB"]["STEPS"][side], 1 - 2 * (d % 2))
            assert coords.setdefault(peer // 2, point) == point
            assert offsets.setdefault(peer // 2, (side - back) % 3) == (side - back) % 3
    for h, d in sorted(dist.items()):
        for bit in (0, 1):
            u = 2 * h + bit
            active = not G["GRID"]["drains"](202, u)
            peers = []
            for side in range(3):
                v, back = G["GRID"]["door"](202, u, side)
                assert G["GRID"]["door"](202, v, back) == (u, side)
                peers.append(v if active and not G["GRID"]["drains"](202, v) else -1)
            priority = sorted(v for v in peers if v >= 0)
            priority.extend([-1] * (3 - len(priority)))
            stock, hand = int(active), 0
            if active and bit == d % 2 and d <= stripe:
                first, n = G["RIG"]["TABLE"][bit][coords[h][1] % 4]
                hand = (first - offsets[h]) % 3
                stock += 0 if bit else n
            yield [u, active, peers, priority, stock, hand, 0]


def groups(row, station, pages):
    clock = dict(row["stations"])[station]
    chart = row["chart"] if "chart" in row else row["charts"]
    outgoing, incoming = chart[str(station)]
    slot = 3 + incoming.index(clock)
    word = bytes.fromhex(pages[str(station)])
    result = []
    intake = None
    for receiving, ops in groupby(word, key=lambda op: op >= 3):
        block = list(ops)
        if receiving:
            intake = block
        elif intake is not None:
            if slot in intake:
                assert len(set(intake)) == len(intake)
                result.append(
                    (
                        tuple(incoming[i - 3] for i in intake),
                        tuple(outgoing[i] for i in block),
                    )
                )
            intake = None
    return result


def waveform(row, station, pages):
    return [len(receipts) - 2 for receipts, _ in groups(row, station, pages)]


def link(row, pages, station):
    charts = row["chart"] if "chart" in row else row["charts"]
    n = bytes.fromhex(pages[str(station)])
    out, inc = charts[str(station)]
    for side, v in enumerate(inc):
        theirs = bytes.fromhex(pages[str(v)])
        slot = charts[str(v)][0].index(station)
        assert n.count(3 + side) == theirs.count(slot)
    for side, v in enumerate(out):
        theirs = bytes.fromhex(pages[str(v)])
        slot = 3 + charts[str(v)][1].index(station)
        assert n.count(side) == theirs.count(slot)


@cache
def distances():
    return G["REGION"](CENTRE, 70)


def first_closing_issue(row, station, tick):
    pages = row["pages"]
    clock = dict(row["stations"])[station]
    w = bytes.fromhex(pages[str(station)])
    mark = 3 + row["charts"][str(station)][1].index(clock)
    n = 0
    for serial, op in enumerate(w, 1):
        if op == mark:
            n += 1
        if n == tick and op < 3:
            lengths = [entry[str(station)] for entry in row["lengths"]]
            return row["trigger"][3] + 1 + bisect_left(lengths, serial)
    raise AssertionError("no closing paid issue")


def check_support(data):
    for stripe in (44, 68):
        assert data["atlas"][str(stripe)] == digest(expected(stripe))
    maxima = {}
    for key, arms in data["extended"].items():
        stripe, outer, reverse, delay, shift = map(int, key.split("/"))
        if outer != 75:
            continue
        for row in arms.values():
            source, clock, _, mounted = row["trigger"]
            guard = max(
                distances()[u // 2] + mounted
                for u in {
                    source,
                    clock,
                    *(int(v) for t in row["tickets"] for v in t[:2]),
                }
            )
            for j, (u, _) in enumerate(row["stations"][3:], 3):
                tick = 3 + 2 * j + delay
                closed = first_closing_issue(row, u, tick)
                radius = max(guard, distances()[u // 2] + closed - 1)
                label = (stripe, delay, u)
                maxima[label] = max(radius, maxima.get(label, 0))
    print(
        "Maximum sufficient initial radius by stripe, source delay, receiver",
        sorted(maxima.items()),
    )
    assert max(v for (stripe, _, _), v in maxima.items() if stripe == 68) <= 64
    assert max(maxima.values()) == 66


def at_layer(row, u, layer):
    offset = layer - row["trigger"][3] - 1
    assert offset > 0
    start, stop = (row["lengths"][offset + i][str(u)] for i in (-1, 0))
    raw = bytes.fromhex(row["pages"][str(u)])
    slot = 3 + row["charts"][str(u)][1].index(dict(row["stations"])[u])
    payers = row["charts"][str(u)][1]
    return raw[:stop].count(slot), set(payers[k - 3] for k in raw[start:stop])


def check_physical_clock(ext):
    for rev in (0, 1):
        for shift in (0, 6):
            narrow = ext[f"44/75/{rev}/1/{shift}"]
            wide = ext[f"68/75/{rev}/1/{shift}"]
            assert at_layer(narrow["both"], 63159, 33) == (8, {63152, 63154})
            assert at_layer(narrow["blank"], 63159, 33) == (8, {63154})
            assert at_layer(wide["both"], 63159, 33) == (9, {63152, 63154, 63156})
            assert at_layer(wide["blank"], 63159, 33) == (9, {63154, 63156})
            assert at_layer(narrow["both"], 63159, 35) == (9, {63156})
            assert at_layer(narrow["blank"], 63159, 35) == (9, {63152, 63156})
            assert at_layer(wide["both"], 63159, 37) == (10, {63156})
            # A clock-free pair on the narrow opening is still a paid distinction.
            for arm in ("both", "swapped"):
                row = narrow[arm]
                assert not any(v == 1 for v in waveform(row, 63159, row["pages"]))


def audit_purchase(row, charts):
    for label, bid in row["bids"].items():
        origin, dose = label.split("/")
        pages = {int(u): bytes.fromhex(raw) for u, raw in bid["pages"].items()}
        for site, word in pages.items():
            if site not in RING:
                assert all(op >= 3 for op in word)
                continue
            i = RING.index(site)
            issues = [op for op in word if op < 3]
            assert issues == [(row["hand"][i] + k) % 3 for k in range(len(issues))]
            assert bid["hand"][i] == (row["hand"][i] + len(issues)) % 3
            after = (
                row["stock"][i]
                + (int(dose) if str(site) == origin else 0)
                + len(word)
                - 2 * len(issues)
            )
            assert after == bid["stock"][i] <= 1
            for door, neighbour in enumerate(charts[str(site)][0]):
                bilateral = 3 + charts[str(neighbour)][1].index(site)
                assert issues.count(door) == pages[neighbour].count(bilateral)


def check_surveys(data):
    original = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    surveys = data["surveys"]
    assert len(surveys) == 12
    for rev in (0, 1):
        for tick, label in ((6, "crest"), (7, "trough")):
            natural = surveys[f"{rev}/both/pass/{tick}"]
            loan = surveys[f"{rev}/blank/loan/{tick}"]
            balanced = surveys[f"{rev}/blank/balanced/{tick}"]
            parent = original[f"202/44/{rev}/0"]["both"]["meters"][label]
            assert set(natural["bids"]) == {"None/0", *(f"{u}/40" for u in RING)}
            assert (
                natural["stock"] == parent["stocks"]
                and natural["hand"] == parent["hands"]
            )
            for k, measured in natural["bids"].items():
                assert measured == parent["bids"][k]
            charts = original[f"202/44/{rev}/0"]["both"]["charts"]
            for arm in (natural, loan, balanced):
                audit_purchase(arm, charts)
            assert loan == balanced
            if tick == 6:
                assert natural == loan
            else:
                assert natural["stock"][0] + 1 == loan["stock"][0]
                assert all(natural["bids"][k] != v for k, v in loan["bids"].items())


def check_trigger(data):
    for key, marks in data["trigger_jobs"].items():
        reverse, delay, arm = key.split("/")
        row = data["extended"][f"68/75/{reverse}/{delay}/6"][arm]
        trigger = row["trigger"][0]
        assert set(marks) == {"serial", "next_clock"}
        for name, (serial, bids) in marks.items():
            raw = bytes.fromhex(row["pages"][str(trigger)])[:serial]
            slot = 3 + row["charts"][str(trigger)][1].index(row["trigger"][1])
            if name == "serial":
                assert serial == 29 + 6 * int(delay)
            else:
                assert raw.count(slot) == row["trigger"][2] + 1
            for g, b in bids.items():
                output = bytes.fromhex(b["words"][str(trigger)])
                jobs = b["tickets"]
                assert len(output) == len(jobs)
                assert [int(t[1]) for t in jobs] == [
                    row["charts"][str(trigger)][0][v] for v in output
                ]
                for t in jobs:
                    v = int(t[1])
                    peer = bytes.fromhex(b["words"][str(v)])
                    assert (
                        t[3] in peer and row["charts"][str(v)][1][t[3] - 3] == trigger
                    )
            if name == "serial":
                assert not bids["0"]["tickets"]
                assert len(bids["1"]["tickets"]) == 1
                other = data["trigger_jobs"][f"{reverse}/{delay}/blank"]["serial"][1][
                    "1"
                ]
                assert bids["1"]["words"] == other["words"]
            else:
                assert len(bids["0"]["tickets"]) == (2 if arm == "both" else 1)


def main():
    data = json.loads(gzip.decompress((HERE / "release.json.gz").read_bytes()))
    for key in ["202/44/0/0", "202/44/0/1", "202/44/1/0", "202/44/1/1"]:
        rows = data[key]
        d = int(key[-1])
        for arm, row in rows.items():
            for panel in row["panels"].values():
                for u, _ in row["stations"]:
                    link(row, panel["pages"], u)
            if arm in ("blank", "left", "right"):
                assert (
                    waveform(row, 63159, row["panels"]["pass"]["pages"])[:11]
                    == [0] * 11
                )

        def lobes(arm, mode):
            row = rows[arm]
            return waveform(row, 63159, row["panels"][mode]["pages"])[7 + d : 10 + d]

        assert lobes("both", "pass") == ([1, -1, 0] if not d else [-1, 0, 0])
        assert lobes("blank", "loan") == ([1, 0, 0] if not d else [-1, -1, -1])
        assert lobes("blank", "balanced") == ([1, 0, -1] if not d else [-1, -1, 0])
        assert lobes("both", "absorb") == [0] * 3

    ext = data["extended"]
    assert len(ext) == 24
    for key, arms in ext.items():
        stripe, outer, rev, delay, shift = map(int, key.split("/"))
        for arm, row in arms.items():
            p = row["pages"]
            coords = dict(row["stations"])
            trigger, motor, ordinal, gate = row["trigger"]
            assert gate == ordinal * 4 == 4 * (2 * shift // 3 + delay)
            chart = row["charts"]
            initial = bytes.fromhex(p[str(trigger)])[: row["cuts"][str(trigger)]]
            assert initial.count(3 + chart[str(trigger)][1].index(motor)) == ordinal
            paths = (
                [[65158, 65157, 65180], [64140, 65171, 65180]]
                if shift == 0
                else [[63134, 63129, 63106], [62748, 62725, 63106]]
            )
            order = {
                "blank": (),
                "left": (0,),
                "right": (1,),
                "both": (0, 1),
                "swapped": (1, 0),
            }[arm]
            expected_pairs = [
                pair for i in order for pair in zip(paths[i], paths[i][1:])
            ]
            tickets = row["tickets"]
            assert [tuple(map(int, t[:2])) for t in tickets] == expected_pairs
            seen = Counter()
            for payer, payee, w, z, debit, credit in tickets:
                for u, op, index, is_issue in (
                    (payer, w, debit, True),
                    (payee, z, credit, False),
                ):
                    u = str(u)
                    end = row["cuts"][u] + seen[u] + 1
                    word = bytes.fromhex(p[u])[:end]
                    assert (
                        word[-1] == op
                        and sum((x < 3) == is_issue for x in word) == index
                    )
                    seen[u] += 1
            direct = ext[f"{stripe}/{outer}/{rev}/{delay}/0"][arm]
            if stripe == 44 and not shift:
                original = data[f"202/44/{rev}/{delay}"][arm]["panels"]["pass"]["pages"]
                for u, raw in p.items():
                    if u in original:
                        assert original[u].startswith(raw)
            for j, (u, clock) in enumerate(coords.items()):
                link(row, p, u)
                signal = waveform(row, u, p)
                expected_tick = 2 + 2 * j + delay
                pair = signal[expected_tick - 1 : expected_tick + 1]
                sent = arm in ("both", "swapped") and (not shift or j >= 2)
                if stripe == 68 or j < 3:
                    assert pair == ([1, -1] if sent else [0, 0]), (key, arm, u, pair)
                elif j == 3:
                    assert pair == (
                        [(-1 if delay else 1), (0 if delay else -1)] if sent else [0, 0]
                    )
                elif j == 4:
                    assert pair == [0, 0]
                if shift and j >= 2:
                    assert bytes.fromhex(p[str(u)]) == bytes.fromhex(
                        direct["pages"][str(u)]
                    )
        # Both widths and both schedules admit a raw-record comparison at the same stripe.
        base = ext[f"{stripe}/{75 if stripe == 68 else 47}/0/{delay}/{shift}"]
        for arm, row in arms.items():
            for u, _ in row["stations"]:
                assert row["pages"][str(u)] == base[arm]["pages"][str(u)]
    check_surveys(data)
    check_physical_clock(ext)
    check_support(data)
    check_trigger(data)
    print("All original controls; 120 enlarged-collar and translated-source exposures.")


if __name__ == "__main__":
    assert __debug__
    main()
