"""Freeze two independent forecasts of free motion after a measured source pulse."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
tickets = run_path(str(HERE.parent / "read.py"))["tickets"]


def load_file(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def source_pages(archive, extra, source, dose):
    if source == 0:
        return archive["books"][f"central/{dose}"]
    if source == archive["displaced"]:
        return archive["books"][f"displaced/{dose}"]
    return extra[str(source)][str(dose)]


def starting_survey(panel, roster, sink):
    stock, hand = {}, {}
    for label, (one, two) in panel["bids"].items():
        home = int(label)
        assert (two is None) == bool(one)
        bid = one or two
        flow, _ = tickets(bid, roster, sink)
        own = [dest for (payer, dest), n in flow.items() if payer == home and n == 1]
        assert len(own) == 1
        stock[home] = int(bool(one))
        hand[home] = roster[home][0].index(own[0])
    return stock, hand


def local_route(start, roster, sink, stock, hand):
    """One mobile unit above an otherwise stable opening."""
    advances = Counter()
    route = [start]
    seen = set()
    while (u := route[-1]) != sink and stock[u]:
        state = u, frozenset((v, n % 3) for v, n in advances.items() if n % 3)
        if state in seen:
            raise ValueError("The single-unit control did not clear")
        seen.add(state)
        route.append(roster[u][0][(hand[u] + advances[u]) % 3])
        advances[u] += 1
    return route


def reverse_route(start, sink, roster, first, after, source):
    """Fixed cyclic service and least action determine the held flow."""
    reverse, _ = tickets(first, roster, sink)
    reverse.update(tickets(after, roster, sink)[0])
    reverse.subtract(source)
    assert all(n >= 0 for n in reverse.values())
    reverse = +reverse
    hands = {}
    paid = Counter()
    for (u, _), n in source.items():
        paid[u] += n
    for u, _ in reverse:
        if u in hands:
            continue
        old = str(u)
        tape = bytes.fromhex(first.get(old, "") + after.get(old, ""))
        first_issue = next(op for op in tape if op < 3)
        hands[u] = (first_issue + paid[u]) % 3
    remaining = reverse.copy()
    visits = Counter()
    route = [start]
    totals = Counter()
    for (u, _), n in reverse.items():
        totals[u] += n
    while visits[route[-1]] < totals[route[-1]]:
        u = route[-1]
        v = roster[u][0][(hands[u] + visits[u]) % 3]
        assert remaining[u, v] > 0
        remaining[u, v] -= 1
        visits[u] += 1
        route.append(v)
    assert not +remaining
    return route


def predict():
    training = load_file(HERE / "training.json.gz")
    original = load_file(HERE.parent / "books.json.gz")
    neighbours = load_file(HERE.parent / "projected/neighbours.json.gz")
    result = {}
    for key, panel in training.items():
        archive = original[key]
        sink = archive["sink"]
        roster = {int(u): row for u, row in panel["roster"].items()}
        stock, hand = starting_survey(panel, roster, sink)
        forecasts = {}
        for label, (first, after) in panel["trials"].items():
            s, q, buyer = map(int, label.split("/"))
            source, paid = tickets(
                source_pages(archive, neighbours[key], s, q), roster, sink
            )
            received = Counter()
            for (_, v), n in source.items():
                received[v] += n
            new_stock = {
                u: n + q * (u == s) + received[u] - paid[u] for u, n in stock.items()
            }
            assert set(new_stock.values()) <= {0, 1}
            assert set(paid) | (set(received) - {sink}) <= set(stock)
            new_hand = {u: (h + paid[u]) % 3 for u, h in hand.items()}
            path = local_route(buyer, roster, sink, new_stock, new_hand)
            assert path == reverse_route(buyer, sink, roster, first, after, source)
            forecasts[label] = {
                "source_only_and_reverse": path,
                "prices_only": local_route(buyer, roster, sink, new_stock, hand),
                "doors_only": local_route(buyer, roster, sink, stock, new_hand),
            }
        result[key] = forecasts
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions; optional --record freezes a new prediction file."
        )
    answers = predict()
    encoded = json.dumps(answers, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "forecasts.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as file:
            file.write(gzip.compress(encoded, mtime=0))
    assert gzip.decompress(path.read_bytes()) == encoded
    print(
        sum(map(len, answers.values())),
        "ordered forecasts agree from the two independent procedures",
    )
