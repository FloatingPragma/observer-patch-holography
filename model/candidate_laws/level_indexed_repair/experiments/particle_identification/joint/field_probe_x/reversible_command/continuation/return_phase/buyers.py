"""Read a return from both ends and test the detector with its original codebook."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE / "phase.py"))
S, LOAD, TEST = Q["S"], Q["LOAD"], Q["M"]["TEST"]
N, W, P, Z = CREW = TEST["CREW"]
BUY = {W: 32670726, P: 33360896, Z: 33358338}


def calibrate():
    # Fix before scoring any records of the changed instrument.
    mount = "5/1"
    old = LOAD(HERE / "books.json.gz")[mount]["ordinary"]
    extra = LOAD(HERE / "transient.json.gz")[mount]
    rows = [(Q["word"](r["drive"]), S["direct"](k)[0]) for k, r in old.items()]
    rows += [
        (Q["word"](r["drive"]), S["charge"](tuple(map(int, k)))[0])
        for k, r in extra.items()
    ]
    assert len({S["direct"](k) for k in old}) == 54 and len(extra) == 27
    book = Q["codebook"](rows, 21, 18)
    assert len(book) == 42
    return book


def replay(job, graph, hands, dates, source, crew):
    # One grant, with every active pocket starting and ending at one resident.
    payer = source
    local = {}
    for u, v, k, i, d, c in job["tickets"]:
        assert u == payer and u in crew and 0 <= k < 3 and 3 <= i < 6
        assert hands[u] == k and graph[u][0][k] == v and graph[v][1][i - 3] == u
        for observer, entry, date in ((u, k, d), (v, i, c)):
            axis = observer, entry >= 3
            assert date > 0 and (axis not in dates or date == dates[axis] + 1)
            dates[axis] = date
            local.setdefault(str(observer), bytearray()).append(entry)
        hands[u] = (k + 1) % 3
        payer = v
    assert payer not in crew
    assert job["words"] == {u: r.hex() for u, r in local.items()}


def word(jobs, u):
    return bytes.fromhex("".join(x["words"].get(str(u), "") for x in jobs))


def count(arm, leaf, graph, start, book, enabled):
    buyer = BUY[leaf]
    crew = (*CREW, buyer) if enabled else CREW
    name = next(k for k, v in TEST["LOCAL"].items() if v == leaf)
    unit = 13 * S["direct"](name)[0] % 18
    drive = arm["drive"]
    assert len(drive) == (47 if enabled else 54)
    assert set(arm["tests"]) == {"0", "18", "47"}
    hands, dates = start.copy(), {}
    returns = 0
    emitted = Counter()
    readings = []
    for n in range(len(drive) + 1):
        if n:
            row = drive[n - 1]
            replay(row, graph, hands, dates, leaf, crew)
            returns += sum((u, v) == (buyer, leaf) for u, v, *_ in row["tickets"])
            emitted.update(u for u, *_ in row["tickets"])
        assert (hands == start) == (n % (47 if enabled else 18) == 0)
        if str(n) in arm["tests"]:
            probe = arm["tests"][str(n)]
            assert len(probe) == 18
            h, t = hands.copy(), dates.copy()
            for shot in probe:
                replay(shot, graph, h, t, Z, CREW)
            z = word(probe, Z)[:21]
            value = 13 * book[z] % 18
            assert (value - unit * returns) % 18 == unit * n % 18
            readings.append((value, returns))
    assert [r for _, r in readings] == ([0, 3, 7] if enabled else [0, 0, 0])
    assert emitted == Counter(
        {
            N: 27,
            leaf: 63,
            **{u: 9 for u in BUY if u != leaf},
            **({buyer: 21} if enabled else {}),
        }
    )
    return readings


def signed(entries, graph):
    # Read N's own 13 entries only. The six response symbols follow six payments.
    assert (
        len(entries) == 13 and 3 <= entries[0] < 6 and graph[N][1][entries[0] - 3] == W
    )
    reports = {P: [], Z: []}
    for k, i in zip(entries[1::2], entries[2::2], strict=True):
        assert 0 <= k < 3 and 3 <= i < 6
        paid, received = graph[N][0][k], graph[N][1][i - 3]
        assert received in (paid, W)
        if paid != W:
            reports[paid].append(int(received == paid))
    decode = {(1, 0): 0, (0, 0): 1, (0, 1): 2}
    p, z = (decode[tuple(reports[u])] for u in (P, Z))
    return (int(graph[N][0][entries[1]] == Z) + z - p) % 3


def all_starts(graph, start):
    # Finite proof on every opening, independent of the funded sign trials.
    books = []
    for crew in (CREW, (*CREW, BUY[W])):
        words = {}
        for offsets in product(range(3), repeat=len(crew)):
            h = {u: (start[u] + j) % 3 for u, j in zip(crew, offsets, strict=True)}
            seq = []
            for _ in range(24):
                u = W
                for _ in range(80):
                    k = h[u]
                    h[u] = (k + 1) % 3
                    v = graph[u][0][k]
                    if u == N:
                        seq.append(k)
                    if v == N:
                        seq.append(3 + graph[N][1].index(u))
                    if v not in crew:
                        break
                    u = v
                else:
                    raise AssertionError("Uncleared grant")
                if len(seq) >= 13:
                    break
            x = bytes(seq[:13])
            a, b = S["charge"](offsets[:4])
            assert signed(x, graph) == (a - b) % 3
            assert words.setdefault(x, (a - b) % 3) == (a - b) % 3
        books.append(words)
    assert books[0] == books[1] and len(books[0]) == 27


def optical(mount, graph):
    calls = LOAD(HERE / "cuts.json.gz")[mount]
    past = LOAD("intact.json.gz")[mount]["captures"]
    past["WZ"] = LOAD("fork.json.gz")[mount]["Z"]
    expected = {"W": (0, 0), "N": (0, 0), "P": (0, 1), "WZ": (1, 1), "Z": (1, 0)}
    assert set(calls) == set(past) == set(expected)
    for k, values in expected.items():
        out = []
        for arm in ("intact", "withdrawn"):
            row = past[k][arm]
            local = row["start"]
            assert all(local[str(u)][0] == 1 for u in (*CREW, BUY[W]))
            words = []
            for setting in ("stop", "pay"):
                active = CREW if setting == "stop" else (*CREW, BUY[W])
                hands = {int(u): j for u, (_, j) in local.items()}
                dates = {}
                for u, v, _, _, d, c in row["prelude"]["tickets"]:
                    dates[u, False] = d
                    dates[v, True] = c
                series = calls[k][arm][setting]
                assert len(series) == 24
                for shot in series:
                    replay(shot, graph, hands, dates, W, active)
                prefix = word(series, N)[:13]
                assert sum(e >= 3 for e in prefix) == 7
                words.append(prefix)
            assert words[0] == words[1]
            out.append(signed(words[0], graph))
        assert tuple(out) == values
        print(mount, k, "flight and withdrawal", out, "signed change", out[0] - out[1])


def main():
    book = calibrate()
    old = LOAD("books.json.gz")
    data = LOAD(HERE / "buyers.json.gz")
    signs = LOAD(HERE / "signs.json.gz")
    assert set(old) == set(data) == set(signs) == {"5/1", "6/-1"}
    for mount, panel in data.items():
        graph = {int(k): v for k, v in panel["chart"].items()}
        assert panel["preparation"] == old[mount]["preparation"]
        assert all(graph[int(u)] == v for u, v in old[mount]["chart"].items())
        opening = panel["preparation"]["start"]
        assert all(n == 1 for n, k in opening.values())
        start = {int(u): k for u, (n, k) in opening.items()}
        assert set(panel["rows"]) == set("WPZ")
        for name, arms in panel["rows"].items():
            leaf = TEST["LOCAL"][name]
            buyer = BUY[leaf]
            assert graph[buyer][0][start[buyer]] == leaf
            assert set(graph[buyer][0]) & set(CREW) == {leaf}
            values = [
                count(arms[k], leaf, graph, start, book, k == "pay")
                for k in ("stop", "pay")
            ]
            left, right = (arms[k]["drive"] for k in ("stop", "pay"))
            for u in CREW:
                if u != leaf:
                    assert word(left, u) == word(right, u)
            assert len(word(left, N)) == len(word(right, N)) == 54
            assert len(word(right, leaf)) - len(word(left, leaf)) == 7
            print(mount, name, "stopped then paying (reading, returns)", values)
        all_starts(graph, start)
        optical(mount, graph)
        for setting in ("stop", "pay"):
            active = CREW if setting == "stop" else (*CREW, BUY[W])
            for k, signal in (("blank", 0), ("W", 0), ("P", 2), ("Z", 1)):
                arm = signs[mount][setting][k]
                h, t = start.copy(), {}
                if k == "blank":
                    assert arm["load"] is None
                else:
                    replay(arm["load"], graph, h, t, TEST["LOCAL"][k], active)
                assert len(arm["drive"]) == 24
                for job in arm["drive"]:
                    replay(job, graph, h, t, W, active)
                assert signed(word(arm["drive"], N)[:13], graph) == signal
        print(
            mount,
            "27 local words across 324 starts. Native blank, W, P, Z gave 0, 0, -1, +1 in both modes.",
        )


if __name__ == "__main__":
    assert __debug__
    main()
