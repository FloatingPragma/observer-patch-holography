"""Read the full free continuation and match every issue to its receiving record."""

from collections import defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
N, K, B = 32674335, 32674328, 32674330


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def follow(chart, trial, active):
    stock = {int(u): n for u, (n, _) in trial["residents"].items()}
    hands = {int(u): h for u, (_, h) in trial["residents"].items()}
    words = {int(u): bytes.fromhex(raw) for u, raw in trial["books"].items()}
    assert len(stock) == 19 and set(stock) <= set(chart)
    assert [u for u, n in stock.items() if n > 1] == ([N] if active else [])
    assert sum(stock.values()) == 19 + int(active)
    seen = defaultdict(int)
    source = next((u for u, n in stock.items() if n > 1), None)
    path = []
    dates = {N: [], K: []}
    while source is not None:
        assert stock[source] == 2
        out = hands[source]
        dest = chart[source][0][out]
        assert dest is not None
        incoming = 3 + chart[dest][1].index(source)
        for u, op, peer in ((source, out, dest), (dest, incoming, source)):
            assert words[u][seen[u]] == op
            seen[u] += 1
            if u in dates:
                date = trial["cuts"].get(str(u), 0) + seen[u]
                dates[u].append((date, "out" if op < 3 else "in", peer))
        if not path:
            path.append(source)
        path.append(dest)
        hands[source] = (out + 1) % 3
        stock[source] -= 1
        stock[dest] = stock.get(dest, 0) + 1
        source = dest if stock[dest] > 1 else None
    assert {u: len(page) for u, page in words.items()} == dict(seen)
    assert stock == {int(u): n for u, n in trial["end"].items()}
    assert max(stock.values()) == 1 and trial["sink"] == trial["end_sink"]
    return path, dates


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    free = load(HERE / "books.json.gz")
    old = load(HERE.parents[1] / "books.json.gz")
    clocks = load(HERE.parent / "books.json.gz")
    assert (
        set(free)
        == set(old)
        == set(clocks)
        == {f"{w}/{p}/{r}" for w in (3, 5) for p in (0, 1) for r in (0, 1)}
    )
    expected = {
        f"{arm}/{h}/{a}"
        for arm in ("blank", "flight", "local")
        for h in ((0, N) if arm == "flight" else (0,))
        for a in (0, 1)
    }
    routes = {}
    for panel, item in free.items():
        chart = {int(u): row for u, row in item["chart"].items()}
        assert set(item["runs"]) == expected
        for case, row in item["runs"].items():
            arm, hold, align = case.split("/")
            hold, align = int(hold), int(align)
            source = old[panel]["singles"][arm]
            closed = clocks[panel][f"{arm}/{N}/{hold}/{align}"]
            assert row["setup"] == closed["setup"] and row["sink"] == 2 * align + bool(
                hold
            )
            cuts = defaultdict(int)
            for books in (source["capture"], source["paid"], row["setup"]):
                for u, raw in books.items():
                    cuts[u] += len(bytes.fromhex(raw))
            assert row["cuts"] == cuts
            running = arm != "blank" and not hold
            path, dates = follow(chart, row, running)
            expected_route = (
                (
                    [N, K, N, B, 32674315, 32674318, 32674317, 32676882]
                    if align
                    else [N, K, 32674307]
                )
                if running
                else []
            )
            assert path == expected_route
            if running and align:
                assert dates == {
                    N: [(2, "out", K), (3, "in", K), (4, "out", B)],
                    K: [(3, "in", N), (4, "out", N)],
                }
            if running and not align:
                assert dates[N] == [(2, "out", K)] and dates[K] == [
                    (1, "in", N),
                    (2, "out", 32674307),
                ]
            if arm == "local":
                same = item["runs"][f"flight/{hold}/{align}"]
                assert row["books"] == same["books"] and row["end"] == same["end"]
            assert routes.setdefault(case, (path, dates)) == (path, dates)
    for case, (path, dates) in routes.items():
        print(case, path or "quiet", dates)
    print("All 64 full-collar releases reconstructed through terminal quiescence.")


if __name__ == "__main__":
    main()
