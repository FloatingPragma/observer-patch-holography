"""Independently follow each paid flight from its two-ended local journals."""

from collections import Counter, deque
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def flight(source, row, roster, collector):
    left = {int(u): deque(bytes.fromhex(s)) for u, s in row["words"].items()}
    edges = []
    loss = 0
    u = source
    while left.get(u):
        send = left[u].popleft()
        assert send % 8 < 3
        v = roster[str(u)]["doors"][send % 8]
        edges.append((u, v, send // 8))
        if v in collector:
            loss += 1
            break
        receive = left[v].popleft()
        assert 3 <= receive % 8 < 6 and receive // 8 == send // 8
        assert roster[str(v)]["incoming"][receive % 8 - 3] == u
        u = v
    assert not any(left.values()) and loss == row["loss"]
    return edges


def receipt_dates(raw, seed):
    date = seed
    for word in bytes.fromhex(raw):
        if word % 8 >= 3:
            date += 1
            yield date, word // 8


def seals(bank):
    for target, entry in bank["seals"].items():
        source = entry["source"]
        paid, got = Counter(), Counter()
        for h, words in entry["row"]["words"].items():
            for w in bytes.fromhex(words):
                j = w % 8
                if j < 3:
                    v = bank["roster"][h]["doors"][j]
                    if v not in bank["collector"]:
                        paid[int(h), v, w // 8] += 1
                else:
                    u = bank["roster"][h]["incoming"][j - 3]
                    got[u, int(h), w // 8] += 1
        assert paid == got and paid[source, int(target), 16] >= 1


def one_way(bank, stages, programme):
    outcomes = []
    both = 0
    for arm, trials in bank["rows"].items():
        for stage, trial in zip(stages, trials, strict=True):
            for home, pair in trial["shots"].items():
                cold, marked = (
                    flight(int(home), r, bank["roster"], bank["collector"])
                    for r in pair
                )
                assert cold == [(u, v, 0) for u, v, tag in marked] and all(
                    tag == 16 for _, _, tag in marked
                )
                seen = 0
                for w in bank["targets"]:
                    dates = list(
                        receipt_dates(
                            pair[1]["words"].get(str(w), ""), trial["starts"][str(w)]
                        )
                    )
                    hits = [(i, u) for i, (u, v, t) in enumerate(marked, 1) if v == w]
                    assert len(dates) == len(hits)
                    if hits:
                        seen += 1
                        outcomes.append(
                            (
                                programme,
                                stage,
                                arm,
                                "ABC"[bank["homes"].index(int(home))],
                                w,
                                dates,
                                hits,
                            )
                        )
                both += seen == 2
    assert not both
    return outcomes


def swap(label):
    return label & ~6 | (label & 2) << 1 | (label & 4) >> 1


def radar(bank):
    cases = []
    for arm, x in bank["rows"].items():
        w = x["w"]
        _, b, c = bank["homes"]

        def track(start, data):
            return flight(start, data, bank["roster"], bank["collector"])

        for h, (p, q) in x["source_labels"].items():
            o1 = track(int(h), p)
            o2 = track(int(h), q)
            assert o2 == [(u, v, swap(t)) for u, v, t in o1]
            ts = [t for u, v, t in o1 if v == w]
            assert ts and set(ts) == {2 if int(h) == b else 4}
        count = Counter()
        carry = []
        for j, tr in enumerate(x["flights"], 1):
            paths = {k: track(w, tr[k]) for k in ("plain", "fresh", "swapped", "live")}
            f = paths["fresh"]
            assert paths["plain"] == [(u, v, 0) for u, v, t in f]
            assert paths["swapped"] == [(u, v, swap(t)) for u, v, t in f]
            assert [(u, v) for u, v, t in paths["live"]] == [(u, v) for u, v, t in f]
            clock = tr["clock"][str(w)][0]
            mask = 16
            hit = []
            for i, (u, v, t) in enumerate(f, 1):
                if u == b:
                    mask |= 2
                if u == c:
                    mask |= 4
                assert t == mask
                if v == w:
                    clock += 1
                    if mask & 6:
                        hit.append((i, clock, mask))
            count["any return"] += any(v == w for _, v, _ in f)
            count["B reached"] += any(v == b for _, v, _ in f)
            count["C reached"] += any(v == c for _, v, _ in f)
            if any(v == w and t & 6 for _, v, t in paths["live"]):
                carry.append(j)
            if hit:
                cases.append((arm, j, tr["clock"][str(w)], hit))
        assert (
            count["any return"],
            count["B reached"],
            count["C reached"],
            len(carry),
        ) == ((17, 6, 5, 17) if arm == "02" else (13, 0, 0, 0))
        print("Radar", arm, dict(count))
    return cases


def main():
    sweep = load("books.json.gz")
    seals(sweep)
    hits = one_way(sweep, range(6), "sweep")
    for caller, program in load("prefixes.json.gz").items():
        hits += one_way(program["bank"], program["marks"], caller[-6:])
    for h in hits:
        print(
            "Outward",
            h[0],
            h[1],
            h[2],
            h[3],
            str(h[4])[-6:],
            h[5],
            [(i, str(u)[-6:]) for i, u in h[6]],
        )
    rooms = load("radar.json.gz")
    prices = load("prices.json.gz")
    for arm, rows in prices.items():
        for j, quotes in rows.items():
            costs = []
            for h, (k, words) in zip(rooms["homes"], quotes, strict=True):
                signed = flight(
                    h, {"words": words, "loss": 0}, sweep["roster"], sweep["collector"]
                )
                assert len(signed) == 1
                costs.append(k)
            assert (
                costs == ([1, 1, 2] if arm == "01" else [1, 2, 1])
                if j == "original"
                else costs == [1, 1, 1]
            )
    near, far = sweep["targets"]
    solo = {
        (programme, cut, arm, site): set()
        for programme, cut, arm, _, site, _, _ in hits
    }
    for programme, cut, arm, home, site, _, _ in hits:
        solo[programme, cut, arm, site].add(home)
    assert {k for k, v in solo.items() if {"B", "C"} <= v} == {
        ("sweep", 4, "02", near),
        ("576078", 18, "01", far),
    }
    result = radar(rooms)
    assert result == [
        ("02", 2, [5, 9], [(92, 8, 18)]),
        ("02", 6, [10, 18], [(68, 14, 22)]),
        ("02", 16, [26, 44], [(76, 27, 22)]),
    ]
    print("Fresh target-marked returns", result)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
