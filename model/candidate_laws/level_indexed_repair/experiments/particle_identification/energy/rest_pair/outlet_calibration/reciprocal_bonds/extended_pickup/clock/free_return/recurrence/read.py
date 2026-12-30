"""Pair signed, locally ordered receipts without a service-tick clock."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
N, K, B, Z, F, G = 32674335, 32674328, 32674330, 32674332, 32674307, 32674317
FORECAST = [N, K, N, B, N, Z, N, K, F, K, G, K, N]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def flight(chart, row):
    """On an isolated surplus its next owner must accept the matched payment."""
    words = {int(u): bytes.fromhex(s) for u, s in row["books"].items()}
    stock = {int(u): n for u, (n, _) in row["residents"].items()}
    doors = {int(u): h for u, (_, h) in row["residents"].items()}
    for u, v, op, incoming, *_ in row["survey"]:
        assert chart[u][0][op] == v and chart[v][1][incoming - 3] == u
        if u in stock:
            assert op == doors[u]
    pos = Counter()
    live = [u for u, n in stock.items() if n > 1]
    assert live in ([], [N])
    path = live.copy()
    while live:
        u = live.pop()
        assert stock[u] == 2
        op = doors[u]
        v = chart[u][0][op]
        assert v is not None
        for home, tag in ((u, op), (v, 3 + chart[v][1].index(u))):
            assert words[home][pos[home]] % 8 == tag
            pos[home] += 1
        doors[u] = (op + 1) % 3
        stock[u] -= 1
        stock[v] = stock.get(v, 0) + 1
        if stock[v] > 1:
            live.append(v)
        path.append(v)
    assert {u: len(w) for u, w in words.items()} == dict(pos)
    assert (
        stock == {int(u): s for u, s in row["end"].items()}
        and row["sink"] == row["end_sink"]
    )
    return path


def times(books, chart, initial_credit):
    """For each signed contact keep its local event index and paid receipt count."""
    out = defaultdict(list)
    inc = defaultdict(list)
    for u, words in books.items():
        credits = initial_credit.get(u, 0)
        for pos, tag in enumerate(words, 1):
            op = tag % 8
            assert op < 6
            if op < 3:
                out[u, chart[u][0][op]].append((pos, credits))
            else:
                credits += 1
                inc[u, chart[u][1][op - 3]].append((pos, credits))
    return out, inc


def complete_calls(u, v, out, inc):
    """End a call on a K-to-N reply issued after K saw that call, before N's next call."""
    calls, received = out[u, v], inc[v, u]
    replies, arrived = out[v, u], inc[u, v]
    assert len(calls) == len(received) and len(replies) == len(arrived)
    closed = []
    for j, (pos, _) in enumerate(calls):
        opportunity = next(
            (i for i, (q, _) in enumerate(replies) if q > received[j][0]), None
        )
        if opportunity is None:
            continue
        end = arrived[opportunity][0]
        if pos < end and (j + 1 == len(calls) or end < calls[j + 1][0]):
            closed.append((j, opportunity))
    return closed


def patch():
    archive = load(HERE / "books.json.gz")
    pred = load(HERE.parent / "books.json.gz")
    original = load(HERE.parents[2] / "books.json.gz")
    unique = {}
    for k, cases in archive.items():
        chart = {int(i): line for i, line in pred[k]["chart"].items()}
        assert set(cases) == {
            "flight/both",
            "flight/without_z",
            "flight/without_f",
            "flight/neither",
            "flight/side_doors_as_found",
            "flight/withheld",
            "blank/both",
            "local/both",
        }
        for key, row in cases.items():
            arm, control = key.split("/")
            setup = original[k]["singles"][arm]
            before = Counter()
            credit = Counter()
            for raw in (setup["capture"], setup["paid"], row["setup"]):
                for u, s in raw.items():
                    word = bytes.fromhex(s)
                    before[int(u)] += len(word)
                    credit[int(u)] += sum(x % 8 >= 3 for x in word)
            assert dict(before) == {int(u): n for u, n in row["cuts"].items()}
            residents = row["residents"]
            for u, alive in (
                (Z, control not in ("neither", "without_z")),
                (F, control not in ("neither", "without_f")),
            ):
                assert (str(u) in residents) == alive
            survey = {u: v for u, v, *_ in row["survey"]}
            assert survey[N] == K and survey[K] == N
            if control != "side_doors_as_found":
                assert all(survey[u] == v for u, v in ((B, N), (Z, N), (F, K), (G, K)))
            purchases = [(step[1][0], step[1][1]) for step in row["jobs"]]
            assert all(step[0] == "turn" for step in row["jobs"])
            pay, receive = times(
                {int(u): bytes.fromhex(s) for u, s in row["setup"].items()}, chart, {}
            )
            assert Counter(purchases) == Counter(
                {edge: len(orders) for edge, orders in pay.items()}
            )
            assert all(
                len(orders) == len(receive[v, u]) for (u, v), orders in pay.items()
            )
            path = flight(chart, row)
            words = {int(u): bytes.fromhex(s) for u, s in row["books"].items()}
            out, inc = times(words, chart, credit)
            pairs = complete_calls(N, K, out, inc)
            if arm == "blank" or control == "withheld":
                assert path == []
            elif control == "both":
                assert path[: len(FORECAST)] == FORECAST and len(pairs) >= 2
            elif control.startswith("without") or control == "neither":
                assert len(pairs) <= 1
            results = (
                path,
                len(pairs),
                [c for _, c in out[N, K]],
                [c for _, c in out[K, N]],
            )
            assert unique.setdefault(key, results) == results
            if key == "local/both":
                assert row["books"] == cases["flight/both"]["books"]
    for key, (path, count, n, k) in unique.items():
        print(
            key,
            "transfers",
            max(0, len(path) - 1),
            "exchanges",
            count,
            "issue receipt dates",
            n,
            k,
            "end",
            path[-1:],
        )


def spheres():
    for lvl, sphere in load(HERE / "spheres.json.gz").items():
        sink = sphere["sink"]
        workers = [i for i, s in enumerate(sphere["opening"][:-1]) if s]
        chart = {u: (sphere["near"][u], sphere["priority"][u]) for u in workers}
        assert set(sphere["trials"]) == {
            f"{u}/{dose}" for u in workers for dose in (1, 2)
        }
        summary = defaultdict(Counter)
        for name, case in sphere["trials"].items():
            n, dose = map(int, name.split("/"))
            words = {int(u): bytes.fromhex(s) for u, s in case["books"].items()}
            out, inc = times(words, chart, dict(enumerate(sphere["credit"])))
            for (u, v), tickets in list(out.items()):
                if v != sink:
                    assert len(tickets) == len(inc[v, u])
            for (v, u), receipts in inc.items():
                assert len(receipts) == len(out[u, v])
            local_stock = Counter({u: sphere["opening"][u] for u in workers})
            local_stock[n] += dose
            for (u, v), tickets in out.items():
                local_stock[u] -= len(tickets)
                local_stock[v] += len(tickets)
            assert (
                local_stock.pop(sink)
                == dose
                == case["end_sink"] - sphere["opening"][sink]
            )
            assert all(s == 1 for s in local_stock.values())
            if lvl == "1" and n == 37:
                k = 100
                expected = [513, 516, 519, 522] if dose == 1 else [513, 515, 518, 521]
                closed = complete_calls(n, k, out, inc)
                assert [out[n, k][j][1] for j, _ in closed] == expected
                assert [inc[n, k][i][1] for _, i in closed] == [514, 517, 520, 523]
            # Each observer can keep its retained balance from the opening, the
            # declared grant and its own receipts and signed payments.
            balance = sphere["opening"][n] + dose
            before = {}
            for pos, tag in enumerate(words[n], 1):
                before[pos] = balance
                balance += 1 if tag % 8 >= 3 else -1
            assert balance == 1
            for k in chart[n][0]:
                if k == sink:
                    continue
                closed = complete_calls(n, k, out, inc)
                calls = out[n, k]
                summary[dose, "exchange count"][len(closed)] += 1
                for (i, a), (j, b) in zip(calls, calls[1:]):
                    assert b - a == 3 + before[j] - before[i]
                    assert 2 <= before[i] <= dose + 1 and 2 <= before[j] <= dose + 1
                    summary[dose, "call spacing"][b - a] += 1
                    if dose == 1:
                        assert b - a == 3
        for key, nums in sorted(summary.items()):
            print("Level", lvl, "dose", key[0], key[1], dict(sorted(nums.items())))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    patch()
    spheres()
