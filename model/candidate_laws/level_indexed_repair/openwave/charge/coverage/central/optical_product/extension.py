"""Use one more payer to select between the two drive-dependent answers."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def check(r, books, labels, codes):
    names, sites, load, peers = (r[k] for k in ("NAMES", "SITES", "load", "peers"))
    modes = "WD"
    b, x = r["STAR"]["B"], 32676889
    assert peers(b) == (names["T"], names["D"], 32676874)
    assert set(peers(32676874)).isdisjoint(sites)
    # If B's outside recipient carried -1, the D drive could balance locally too.
    assert (labels["train/1/0"][1] + labels["panel/1/0"][1] - 1) % 3 == 0
    assert peers(x) == (32676876, names["D"], 32676866)
    rows = load(HERE / "turns.json.gz")
    assert set(rows) == {"B", "X"}
    edges = set()
    for name, u in (("B", b), ("X", x)):
        row = rows[name]
        expected = []
        for door, v in enumerate(peers(u)):
            expected.append([door, 3 + r["inbound"](v).index(u), 1])
        assert row["paid"] == expected
        assert row["opening"] == row["final"] == [[], 1, expected[0][:2]]
        assert row["first"] == [[], 1 if name == "B" else 2, expected[0][:2]]
        assert row["books"]["0/0"] == books["test/TD" if name == "B" else "panel/1/0"]
        size = 3 if name == "B" else 1
        assert set(row["books"]) == {
            f"{a}/{h}" for a in range(size) for h in range(size)
        }
        for pair, raw in row["books"].items():
            before = labels["panel/" + pair]
            after = tuple(codes[m][r["circle"](r["word"](raw[m]))] for m in modes)
            if name == "B":
                edges.add((before, after))
            else:
                assert before == (0, 0) and after == (2, 0)
    assert edges == {((a, h), (a, (h + 1) % 3)) for a in range(3) for h in range(3)}
    # Independent 36-site calibration. No coefficient above used this table.
    cal = run_path(str(r["OPT"].parents[2] / "charge/read.py"))
    q, offset = cal["calibrate"](load(cal["HERE"] / "books.json.gz"))

    def gain(u):
        return q.get(u, 0)

    assert [gain(v) for v in peers(b)] == [1, 2, 0]
    assert [gain(v) for v in peers(x)] == [0, 2, 1]
    assert gain(b) == gain(x) == 0
    assert all(gain(v) == 0 for u in sites for v in peers(u) if v not in sites)
    assert all(
        gain(names[letter]) == a
        for letter, a in zip("CTMZNDW", (0, 1, 1, 1, 0, 2, 0), strict=True)
    )
    for u in (*sites, b, x):
        costs = offset.get(u, [0, 0, 0])
        for i, v in enumerate(peers(u)):
            assert (costs[(i + 1) % 3] - costs[i] - gain(u) + gain(v)) % 3 == 0

    def account(panel):
        return (
            sum(
                gain(u) * panel[u][0] + offset.get(u, [0, 0, 0])[panel[u][1]]
                for u in sites
            )
            % 3
        )

    # Check the whole trained W answer, including all offsets and openings.
    table = r["transitions"]()
    _, values = r["exhaustive"](table, codes["W"], "W")
    gaps = Counter(
        (y - account(dict(zip(sites, ((1, h) for h in s), strict=True)))) % 3
        for s, y in values.items()
    )
    assert len(gaps) == 1 and gaps.total() == 2187
    # P listens after every worker has received one priming grant.
    prime = sum(map(gain, sites)) % 3
    assert prime == 2
    gap = (next(iter(gaps)) + prime) % 3
    assert gap == 0
    paired = load(r["OPT"] / "paired_star.json.gz")
    for key, trial in paired["trials"].items():
        for cut, price in trial["prices"].items():
            panel = r["STAR"]["price_panel"](price)
            assert (labels[key + "/" + cut][0] - account(panel)) % 3 == gap
    return gap


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    reader = run_path(str(HERE / "read.py"))
    gap = check(reader, *reader["verify"]())
    print(
        f"Both turns verified. All nine B comparisons select the W reading. Origin offset {gap}."
    )
