"""Score the receiver's enrolled credit windows using only paired local words."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def pages(raw, roster):
    sent, received, books = Counter(), Counter(), {}
    for name, word in raw.items():
        u = int(name)
        doors, payers = (roster[name][field] for field in ("doors", "incoming"))
        events = []
        for op in bytes.fromhex(word):
            assert 0 <= op < 6
            if op < 3:
                v = doors[op]
                sent[u, v] += 1
                events.append(("pay", v))
            else:
                v = payers[op - 3]
                received[v, u] += 1
                events.append(("get", v))
        books[u] = events
    # The nth issue matches the nth entry on the corresponding receiving door.
    assert sent == received
    return books


def first_path(books, route, overlap=None):
    for i, (u, v) in enumerate(zip(route, route[1:])):
        expected = ([("get", route[i - 1])] if i else []) + [("pay", v)]
        if overlap is not None and u == overlap:
            lead = books[u]
            assert len(lead) == 4 and lead[0] == ("get", 6 * 4**202 + 9)
            assert lead[1:3] in (expected, expected[::-1]) and lead[3] == (
                "pay",
                route[i - 1],
            )
            continue
        assert books[u][: len(expected)] == expected


def arrivals(books, receiver):
    return [v for kind, v in books.get(receiver, []) if kind == "get"]


def holdings(frames, roster, grants):
    delta = Counter(grants)
    for frame in frames:
        for u, events in pages(frame, roster).items():
            delta[u] += sum(1 if act == "get" else -1 for act, v in events)
    return delta


def isolated_clock(reference, prior):
    data = load(HERE / "isolated.json.gz")
    assert (
        data["receiver"] == reference["receiver"]
        and data["signals"] == reference["signals"]
    )
    assert data["rows"].keys() == reference["rows"].keys()
    routes, clocks, r = data["signals"], data["pilots"], data["receiver"]
    signal, early, late = (p[-2] for p in (routes[0], *clocks))
    assert len({signal, early, late}) == 3 and set(clocks[0]) & set(clocks[1]) == {r}
    assert all(not set(p[:-1]) & set(q[:-1]) for p in clocks for q in routes)
    tally = Counter()
    for key, arm in data["rows"].items():
        pri, short, pilots, name = key.split("/")
        assert arm["flight"] == reference["rows"][key]["flight"]
        roster = data["rosters"][int(pri)]
        index = None if name == "pilots" else int(name[-1]) // 2
        sink = roster[str(early)]["doors"][
            (roster[str(early)]["doors"].index(r) + 1) % 3
        ]
        assert all(sink not in route for route in routes + clocks)
        assert sink not in prior["parked"] and not any(
            str(sink) in frame for frame in arm["flight"]
        )
        for timing, raw in arm["queries"].items():
            obs = pages(raw, roster)
            got = arrivals(obs, r)
            enrolled = []
            if index is not None:
                first_path(obs, routes[index])
                enrolled.append(signal)
            if timing in ("long", "short", "early"):
                first_path(obs, clocks[0])
                enrolled.append(early)
            if timing in ("long", "short", "late"):
                first_path(obs, clocks[1][6 if timing == "short" else 0 :])
                enrolled.append(late)
            assert Counter(got[: len(enrolled)]) == Counter(enrolled)
            if timing in ("long", "short") and index is not None:
                assert (
                    got.index(signal) + 1
                    == ((2, 1, 3) if timing == "long" else (3, 1, 3))[index]
                )
                assert obs[early][2:4] == [("get", r), ("pay", sink)]
                assert obs[sink][0] == ("get", early)
            if timing == "early" and index is not None:
                assert got[:2] == ([signal, early] if index == 1 else [early, signal])
            if timing == "late" and index is not None:
                assert got[:2] == ([late, signal] if index == 2 else [signal, late])
            tally[timing] += 1
    assert tally == dict.fromkeys(("long", "short", "early", "late", "dark"), 56)


def main():
    data = load(HERE / "books.json.gz")
    prior = load(HERE.parent / "pairs/work/books.json.gz")
    echo, switch = (load(HERE / file) for file in ("echo.json.gz", "switch.json.gz"))
    routes, clocks, receiver = (data[k] for k in ("signals", "pilots", "receiver"))
    wells = tuple(p[0] for p in routes)
    signal, early, late = (p[-2] for p in (routes[0], *clocks))
    assert all(p[-2:] == [signal, receiver] for p in routes)
    assert len({signal, early, late}) == 3
    assert [len(p) - 1 for p in (*routes, *clocks)] == [10, 3, 17, 6, 13]
    assert all(len(p) == len(set(p)) for p in (*routes, *clocks))
    assert all(not set(p[:-1]) & set(q[:-1]) for p in clocks for q in routes)
    assert set(clocks[0]) & set(clocks[1]) == {receiver}
    tally = Counter()
    for key, arm in data["rows"].items():
        pri, short, pilots, name = key.split("/")
        context = "/".join((pri, short, pilots))
        enrolled = name in ("0", "2", "4")
        index = None if name == "pilots" else int(name[-1]) // 2
        parent = name if enrolled else "pilots"
        assert arm["flight"] == prior["trials"][f"{context}/{parent}"]["flight"]
        roster = data["rosters"][int(pri)]
        for timing, raw in arm["queries"].items():
            observed = pages(raw, roster)
            got = arrivals(observed, receiver)
            if index is not None:
                first_path(observed, routes[index])
            if timing == "dark":
                assert got == ([] if index is None else [signal])
                continue
            first_path(observed, clocks[0])
            overlap = 8 * 4**202 + 16 if timing == "long" and index == 1 else None
            first_path(observed, clocks[1][0 if timing == "long" else 6 :], overlap)
            if index is None:
                assert got == [early, late]
                continue
            ranks = (2, 1, 3) if timing == "long" else (3, 1, 3)
            expected = [early, late]
            expected.insert(ranks[index] - 1, signal)
            assert got[:3] == expected
            if enrolled:
                standard = data["rows"][f"{context}/standard{name}"]["queries"][timing]
                standard_arrivals = arrivals(pages(standard, roster), receiver)
                assert got == expected and standard_arrivals == expected + (
                    [signal] if index == 1 else []
                )
                tally[timing] += 1

    f = 4**202
    assert 8 * f in data["rosters"][0][str(wells[1])]["doors"]
    for context, row in echo["rows"].items():
        pri, _, pilots = context.split("/")
        r = int(pri)
        deposits = [prior["query"][18 if int(pilots) else 3], wells[1]]
        assert row["deposits"] == deposits and 8 * f in row["changedDoors"]
        real, blank = (prior["trials"][f"{context}/{mode}"] for mode in ("2", "pilots"))
        closed = holdings(real["flight"], prior["rosters"][pri], real["grants"])
        clone = holdings(
            blank["flight"], prior["rosters"][pri], blank["grants"] + deposits
        )
        assert closed == clone
        for timing, trial in row["queries"].items():
            expected = [signal, early, late]
            assert arrivals(
                pages(trial["books"], echo["rosters"][r]), receiver
            ) == expected + [signal]
            for family, result in trial["freshReceiver"].items():
                for lane, word in enumerate(result):
                    inc = [
                        data["rosters"][r][str(receiver)]["incoming"][w - 3]
                        for w in bytes.fromhex(word)
                        if w >= 3
                    ]
                    assert inc == expected + ([signal] if family == "direct" else [])
                    sample = switch["rows"][context]["queries"][timing][
                        f"{family}/{lane}"
                    ]
                    readings = arrivals(pages(sample, switch["rosters"][r]), receiver)
                    assert readings == expected + ([signal] if family == "pair" else [])
                    tally["switched"] += 1
    assert tally == {"long": 24, "short": 24, "switched": 64}
    isolated_clock(data, prior)
    print(
        "24/24 paired preparations: credit ranks 2,1,3. With the shorter second clock: 3,1,3."
    )
    print(
        "All 280 isolated queries verify the enrolled paths; the single-clock controls resolve both markers."
    )
    print(
        "16 equal-stock direct settings return a fourth receipt. All 64 one-door swaps reverse it."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
