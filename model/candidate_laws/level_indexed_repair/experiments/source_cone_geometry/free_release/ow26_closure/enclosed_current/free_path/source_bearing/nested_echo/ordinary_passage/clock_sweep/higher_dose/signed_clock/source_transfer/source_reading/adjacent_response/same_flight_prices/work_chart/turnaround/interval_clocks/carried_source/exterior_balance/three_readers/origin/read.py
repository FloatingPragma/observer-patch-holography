"""Predict the release and later contacts from local readings and earlier single purchases."""

from collections import Counter, defaultdict
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def plain(books):
    out = {}
    for h, word in books.items():
        tape = bytes.fromhex(word)
        assert all(x < 16 for x in tape)
        out[h] = bytes(x & 7 for x in tape).hex()
    return out


def check(folder=HERE.parent):
    s = run_path(str(folder / "stamps.py"))
    src, meter, load = s["SOURCE"], s["BASE"]["METER"], s["archived"]
    opening = load(folder / "past.json.gz")["at25/parked"]
    balances = load(folder.parent / "books.json.gz")
    census = load(folder / "census.json.gz")
    parked = census["trials"]["parked"]
    _, _, roster, sink, _ = src["F"]["F"]["PRIOR"]["input_opening"]()
    for extra in (
        load(folder.parents[1] / "books.json.gz")["enrolled"],
        balances["roster"],
        census["roster"],
    ):
        src["R"]["register"](roster, extra)

    # Buy once on matched copies. Use only the first issue (or none) at the buyer.
    phase = {}
    versions = Counter({int(h): len(bytes.fromhex(w[2])) for h, w in opening.items()})
    buyers = set(map(int, parked))
    assert len(buyers) == 168 and set(opening) == set(parked)
    for key, item in parked.items():
        h = int(key)
        assert item["purchase"] == [h, versions[h], 1]
        if not item["books"]:
            continue
        first = bytes.fromhex(item["books"][key])[0] & 7
        assert first < 3
        earlier = [j for j in bytes.fromhex(opening[key][2]) if j < 3]
        if earlier:
            assert first == (earlier[-1] + 1) % 3
        phase[h] = first
    assert buyers - phase.keys() == {62, 120}

    def forecast(home, prior=()):
        advances = Counter(prior[:-1])
        path = [home]
        while path[-1] in phase:
            u = path[-1]
            v = roster[u][0][(phase[u] + advances[u]) % 3]
            assert (
                v not in prior[-1:]
            )  # the newly filled site would require its own calibration
            path.append(v)
            advances[u] += 1
            assert len(path) < 10000
        return path

    def first_received(h, books):
        word = bytes.fromhex(books[str(h)])
        return roster[h][1][next((op & 7) - 3 for op in word if (op & 7) >= 3)]

    def route(h, books):
        return src["ROUTE"](h, books, roster, sink)[0]

    predicted = {u: forecast(u) for u in buyers}
    for u, path in predicted.items():
        low = {
            h: bytes(j & 7 for j in bytes.fromhex(w)).hex()
            for h, w in parked[str(u)]["books"].items()
        }
        assert path == route(u, low)
    # Require 38's first incoming payment after the balance. It could itself be a buyer.
    origins = {
        u: path
        for u, path in predicted.items()
        if 38 in path[1:] and path[path.index(38, 1) - 1] == 23
    }
    assert set(origins) == {10, 23, 25}
    full = origins[25]
    assert len(full) == 21 and full[:4] == [25, 10, 23, 38] and full[-1] == 207
    assert all(path == full[full.index(u) :] for u, path in origins.items())

    start = s["opening"](opening, roster, sink)
    assert [start[h][h] for h in (38, 10, 12)] == [38, 91, 163]

    def report(path):
        marks = defaultdict(Counter, {h: m.copy() for h, m in start.items()})
        bit = 0
        rows = defaultdict(bytearray)
        seen = []
        for u, v in zip(path, path[1:]):
            if u == 10 and marks[u][u] == 92:
                bit = 1
            rows[str(u)].append(roster[u][0].index(v) + 8 * bit)
            rows[str(v)].append(roster[v][1].index(u) + 3 + 8 * bit)
            s["deliver"](marks, v, marks[u])
            if v == 38 and marks[v][v] == 39:
                seen.append([39, marks[v][0], marks[v][23], bit])
        (first,) = seen
        return first, {h: w.hex() for h, w in rows.items()}

    calls = {tuple(report(path)[0]): u for u, path in origins.items()}
    assert calls == {(39, 153, 58, 0): 23, (39, 156, 59, 0): 10, (39, 156, 59, 1): 25}
    after = {u: {h: forecast(h, path) for h in buyers} for u, path in origins.items()}
    data = load(HERE / "books.json.gz")
    expected = json.loads((folder.parent / "forecast.json").read_text())["rest"]
    assert set(map(int, data)) == set(origins)
    for key, trial in data.items():
        assert first_received(38, trial["source"]) == 23
        u = calls[tuple(trial["first"])]
        assert str(u) == key
        path = origins[u]
        assert trial["purchase"] == [u, versions[u], 1]
        assert report(path) == (trial["first"], trial["source"])
        assert route(u, plain(trial["source"])) == path
        assert first_received(207, trial["source"]) == 162
        counts = versions.copy()
        counts.update(
            {int(h): len(bytes.fromhex(w)) for h, w in trial["source"].items()}
        )
        rest = trial["balance"]
        assert (
            rest["intervention"] is rest["replacement"] is None and not rest["suffix"]
        )
        for job, site in zip(rest["meters"], [89, 143, 207, 89, 143], strict=True):
            clear = dict(job, books=plain(job["books"]))
            assert (
                meter["check_meter"](
                    clear, expected[str(site)], 1, counts, roster, sink
                )
                == 3
            )
        assert counts[12] == versions[12]
        assert set(map(int, trial["later"])) == buyers
        for name, probe in trial["later"].items():
            h = int(name)
            assert probe["purchase"] == [h, counts[h], 1]
            assert route(h, plain(probe["books"])) == after[u][h]

    # Retention and immediate replacement after withdrawal give the same contact paths
    # as the later purchase at 25. Their clocks at the purchase need not match.
    for arm in ("original", "replaced"):
        source = balances["cuts"]["at25"][arm]
        assert route(25, source["suffix"]) == full
        assert set(census["trials"][arm]) == set(parked)
        for buyer, case in census["trials"][arm].items():
            low = {
                h: bytes(x & 7 for x in bytes.fromhex(w)).hex()
                for h, w in case["books"].items()
            }
            assert route(int(buyer), low) == after[25][int(buyer)]

    def at12(path):
        if 12 in path[1:]:
            return path[path.index(12, 1) - 1]

    split = {
        h for h in buyers if [at12(after[u][h]) for u in (23, 10, 25)] == [5, 5, 25]
    }
    assert split == {5, 7, 14, 16, 18, 29, 31, 33, 35, 48, 50, 52, 54, 73, 75}
    for u, sample in data.items():
        for h in split:
            books = sample["later"][str(h)]["books"]
            assert first_received(12, books) == (25 if u == "25" else 5)
    assert sum(after[10][h] != after[25][h] for h in buyers) == 25
    assert {h for h in buyers if after[10][h][-1] != after[25][h][-1]} == {10, 23}
    assert [after[u][10][-1] for u in (23, 10, 25)] == [150, 150, 250]
    assert [after[u][23][-1] for u in (23, 10, 25)] == [150, 150, 250]
    assert [(len(after[u][7]) - 1, len(after[u][52]) - 1) for u in (23, 10, 25)] == [
        (218, 213),
        (216, 211),
        (226, 221),
    ]
    print(
        "Three origins, 15 closed meters, 504 forecast paths, 336 retention/replacement checks."
    )
    print("On 15 later purchases, 12 receives from 25 instead of 5 at credit 164.")

    contact = run_path(str(HERE / "contact.py"))
    contact["pairs"](roster, sink, buyers, phase, origins, after)
    contact["check"](
        load, plain, route, meter, expected, versions, roster, sink, after, data
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
