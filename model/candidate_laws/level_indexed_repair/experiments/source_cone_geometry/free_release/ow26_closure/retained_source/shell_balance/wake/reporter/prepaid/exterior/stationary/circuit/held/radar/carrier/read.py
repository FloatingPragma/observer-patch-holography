"""Match all paid encounters, page authors and independent job offers from the journals."""

from copy import deepcopy
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SHELL = next(h for h in HERE.parents if h.name == "shell_balance")
flight = run_path(str(SHELL / "marker_flights/read.py"))["flight"]
Reader = run_path(str(SHELL.parent / "overlap/pages/read.py"))["Reader"]


def check_pages(reader, sample):
    for key, pair in sample.items():
        h = int(key)
        assert pair == [reader.credit[h], reader.pages[h].get(3)]


def receipt(u, v, tag, roster):
    return {
        str(u): bytes([8 * tag + roster[str(u)]["doors"].index(v)]).hex(),
        str(v): bytes([8 * tag + 3 + roster[str(v)]["incoming"].index(u)]).hex(),
    }


def price(home, offers, roster):
    for i, words in enumerate(offers):
        contacts = flight(home, dict(words=words, loss=0), roster, [])
        assert len(contacts) == int(i == len(offers) - 1)
    return len(offers) - 1


def check(data):
    roster = data["roster"]
    b, c = data["sources"]
    reporter = data["stations"][-1]
    for name, row in data["rows"].items():
        prices = {"B3": (1, 2), "C3": (2, 1), "B2": (1, 2), "blank": (2, 2)}[name]
        for mode, record in row["modes"].items():
            prep = record["formation"]
            author = prep["author"]
            marks = (
                {}
                if mode == "plain"
                else {
                    row["donor"]: 1,
                    b: 6 if mode == "early" else 2,
                    c: 6 if mode == "early" else 2,
                }
            )
            if mode == "route":
                marks.update(dict.fromkeys(data["guards"], 4))
            reader = Reader(marks, roster)
            reader.follow(prep["cut"])
            if author:
                assert reader.credit[author] == 1
                if mode not in ("early", "plain"):
                    assert reader.pages[author].get(3) == [author, 1]
                if mode == "sealed":
                    reader.labels[author] |= 4
            reader.follow(prep["rest"])
            check_pages(reader, prep["book"])
            if name in ("B3", "C3"):
                witness = 20 if name == "B3" else reporter
                expected = {
                    "route": [author, 1],
                    "sealed": [author, 1],
                    "unsealed": [witness, 1],
                    "early": None,
                    "plain": None,
                }[mode]
                assert reader.pages[witness].get(3) == expected
            if name == "B2":
                assert 3 not in reader.pages[20]
            for gid, guide in record.get("guides", {}).items():
                g = int(gid)
                rested = deepcopy(reader)
                trace = flight(g, dict(words=guide["words"], loss=0), roster, [])
                target = [(23, 20), (20, 23), (23, 16)] if g == 23 else [(115, 118)]
                assert [(u, v) for u, v, _ in trace] == target
                rested.follow(guide["words"])
                check_pages(rested, guide["book"])
                for address, arm in guide["arms"].items():
                    caller = int(address)
                    observer = deepcopy(rested)
                    if mode != "plain":
                        assert observer.pages[20].get(3) == [b, 1]
                        observer.labels[caller] |= 16
                    path = flight(caller, dict(words=arm["words"], loss=0), roster, [])
                    control = row["modes"]["plain"]["guides"][gid]["arms"][address]
                    assert flight(
                        caller, dict(words=control["words"], loss=0), roster, []
                    ) == [(u, v, 0) for u, v, t in path]
                    expected = {
                        (23, 20): [(20, 27), (27, 30)],
                        (23, 23): [(23, 18), (18, 29)],
                        (115, 20): [(20, 23), (23, 20)],
                        (115, 23): [(23, 20), (20, 23)],
                    }
                    assert [(u, v) for u, v, _ in path[:2]] == expected[g, caller]
                    for idx in range(3):
                        sample = arm["cuts"][idx]
                        check_pages(observer, sample["book"])
                        assert [
                            price(h, sample["prices"][str(h)], roster) for h in (b, c)
                        ] == [1, 2]
                        if idx < 2:
                            u, v, t = path[idx]
                            observer.follow(receipt(u, v, t, roster))
                    if mode == "route":
                        print("B3 guide", g, caller, expected[g, caller])
            for caller in (20, 23):
                partner = {20: 23, 23: 20}[caller]
                observer = deepcopy(reader)
                case = record["arms"][str(caller)]
                if mode != "plain":
                    observer.labels[caller] |= 16
                path = flight(caller, dict(words=case["words"], loss=0), roster, [])
                control = row["modes"]["plain"]["arms"][str(caller)]
                neutral = flight(
                    caller, dict(words=control["words"], loss=0), roster, []
                )
                assert neutral == [(u, v, 0) for u, v, t in path]
                carried = []
                for index in range(len(path) + 1):
                    if index <= 2:
                        cut = case["cuts"][index]
                        check_pages(observer, cut["book"])
                        amounts = {
                            int(k): price(int(k), v, roster)
                            for k, v in cut["prices"].items()
                        }
                        assert (amounts[b], amounts[c]) == prices
                        if name == "B3":
                            mobile = caller if index % 2 == 0 else partner
                            assert (
                                amounts[mobile] == 0
                                and amounts[partner if mobile == caller else caller]
                                == 1
                            )
                    if index == len(path):
                        break
                    u, v, tag = path[index]
                    if mode != "plain":
                        assert tag & 16
                    carried.append(observer.pages[u].get(3))
                    observer.follow(receipt(u, v, tag, roster))
                check_pages(observer, case["after"])
                ordered = [(u, v) for u, v, _ in path[:2]]
                if name == "B3":
                    mate = partner
                    assert ordered == [(caller, mate), (mate, caller)]
                    samples = case["cuts"]
                    assert [samples[k]["book"][str(mate)][0] for k in range(3)] == [
                        1,
                        2,
                        2,
                    ]
                    assert [samples[k]["book"][str(caller)][0] for k in range(3)] == [
                        1,
                        1,
                        2,
                    ]
                    if caller == 23:
                        assert path[-1][:2] == (23, 16) and len(path) == 3
                    if mode in ("route", "sealed"):
                        assert carried[:2] == (
                            [[b, 1], [b, 1]] if caller == 20 else [None, [b, 1]]
                        )
                        assert case["cuts"][2]["book"]["23"] == [2, [b, 1]]
                        if caller == 23:
                            assert case["after"]["16"] == [1, [b, 1]]
                    elif mode == "unsealed":
                        assert carried[:2] == (
                            [[20, 1], [20, 1]] if caller == 20 else [None, [20, 1]]
                        )
                elif name == "B2" and caller == 23:
                    assert ordered == [(23, 20), (20, 115)]
                else:
                    assert ordered == (
                        [(20, 115), (115, 124)]
                        if caller == 20
                        else [(23, 18), (18, 29)]
                    )
                if mode == "route":
                    print(name, caller, ordered, "page at the two issues", carried[:2])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes())))
