"""Check local science, positive report and acknowledgement using ordinary paid records."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
main = run_path(str(HERE.parents[1] / "read.py"))
graph = run_path(str(HERE.parents[2] / "live_read.py"))["graph"]
load = main["load"]


def first_issue(words, chart):
    return next(chart[281][0][b % 8] for b in bytes.fromhex(words["281"]) if b % 8 < 3)


def encode(destination):
    return {286: 3, 258: 6}[destination]


def until_close(words, chart, receiver, sender, close):
    received = []
    for w in bytes.fromhex(words[str(receiver)]):
        if w % 8 >= 3:
            v = chart[receiver][1][w % 8 - 3]
            received.append(v)
            if v == close:
                return received.count(sender), received
    raise AssertionError("Missing paid closing receipt")


def report(words, chart):
    count, chain = until_close(words, chart, 258, 281, 293)
    return {3: 286, 4: 258}[count], count, chain


def reply(words, chart):
    count, chain = until_close(words, chart, 281, 258, 286)
    return {2: 286, 3: 286, 4: 258}[count], count, chain


def framed(local_book, chart, observer):
    """Read one observer's unsegmented page from the original tracer release."""
    visits = [
        chart[observer][1][w % 8 - 3] for w in bytes.fromhex(local_book) if w % 8 >= 3
    ]
    if observer == 281:
        if 268 not in visits:
            return None
        start = visits.index(268)
        sender, close = 258, 286
        decode = {2: 286, 3: 286, 4: 258}
    else:
        assert observer == 258
        start = 0
        sender, close = 281, 293
        decode = {3: 286, 4: 258}
    left = next(
        (
            j
            for j in range(start, len(visits) - 1)
            if visits[j : j + 2] == [sender, sender]
        ),
        None,
    )
    if left is None or close not in visits[left:]:
        return None
    right = visits.index(close, left) + 1
    return decode[visits[left:right].count(sender)], right


def verify(words, chart, source, cost, sink):
    # Pair all interior entries with the peer and inherited label. The
    # full grant budget is independently recovered from the signed books.
    _, pages = graph(words)
    balance = Counter()
    collected = 0
    for u, page in pages.items():
        for b in page:
            if b % 8 < 3:
                v = chart[u][0][b % 8]
                assert v == sink or v in pages
                collected += v == sink
                balance[u] += 1
            else:
                incoming = chart[u][1][b % 8 - 3]
                assert incoming in pages
                balance[u] -= 1
    assert collected == cost
    assert {k: v for k, v in balance.items() if v} == {source: cost}


def run():
    source = load(main["HERE"].parents[5] / "late.json.gz")["2"]
    chart = {int(u): ports for u, ports in source["chart"].items()}
    sink = source["sink"]
    arms = load(HERE.parents[1] / "books.json.gz")["cases"]
    messages = load(HERE / "books.json.gz")
    assert set(arms) == set(messages) == {"caught", "direct", "delayed"}
    assert messages["direct"] == messages["delayed"]
    shared = {}
    for name, ph in messages.items():
        arm = arms[name]
        flight = arm["flights"]["258"]
        assert all(framed(flight[str(h)], chart, h) is None for h in (258, 281))
        path, stop = main["R"]["flight"](flight, 258, chart, sink)
        truth = first_issue(flight, chart)
        assert stop == sink and path[3] == (281, chart[281][0].index(truth), truth)
        assert truth == (286 if name == "caught" else 258)
        assert len(path) == (9 if name == "caught" else 1532)
        science_payee_clock = arm["clocks"]["281"][0] + 1
        c258 = arm["clocks"]["258"][1] + sum(v == 258 for u, door, v in path)
        c281 = arm["clocks"]["281"][1] + sum(v == 281 for u, door, v in path)
        assert (science_payee_clock, c258) == (
            (1911, 2049) if name == "caught" else (1912, 2052)
        )
        assert set(ph) == {"faithful", "inverted"}
        for setting in ("faithful", "inverted"):
            row = ph[setting]
            size = encode(truth) if setting == "faithful" else 9 - encode(truth)
            words = row["words"]
            verify(words, chart, 281, size, sink)
            reading, count, peers = report(words, chart)
            uninterrupted = flight["258"] + words["258"]
            assert framed(uninterrupted, chart, 258) == (
                reading,
                c258 + len(peers) - arm["clocks"]["258"][1],
            )
            returning = flight["281"] + words["281"]
            assert framed(returning, chart, 281) is None
            assert encode(reading) == size and (reading == truth) == (
                setting == "faithful"
            )
            if size == 3:
                assert peers == [281, 281, 263, 281, 293]
            assert set(row["reply"]) == {"3", "6"}
            assert (c258 + len(peers)) == (
                (2054 if size == 3 else 2055)
                if name == "caught"
                else (2057 if size == 3 else 2058)
            )
            prior281 = c281 + sum(b % 8 >= 3 for b in bytes.fromhex(words["281"]))
            for key, ack in row["reply"].items():
                verify(ack, chart, 258, int(key), sink)
                confirmed, second_count, closing = reply(ack, chart)
                assert framed(returning + ack["281"], chart, 281) == (
                    confirmed,
                    prior281 + len(closing) - arm["clocks"]["281"][1],
                )
                assert encode(confirmed) == int(key)
                assert (confirmed == reading) == (key == str(size))
                if key == str(size) and setting == "faithful":
                    shared[name] = truth
                    print(
                        name,
                        "281 issue",
                        science_payee_clock,
                        "to",
                        truth,
                        "; 258 credit",
                        c258 + len(peers),
                        "count",
                        count,
                        "; 281 acknowledgement credit",
                        prior281 + len(closing),
                        "count",
                        second_count,
                    )
    # Fixed-three uses exactly the runs already made by the two fully crossed
    # policies. Each preparation gives the same five positive receiving peers.
    assert shared == {"caught": 286, "direct": 258, "delayed": 258}
    return shared


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
