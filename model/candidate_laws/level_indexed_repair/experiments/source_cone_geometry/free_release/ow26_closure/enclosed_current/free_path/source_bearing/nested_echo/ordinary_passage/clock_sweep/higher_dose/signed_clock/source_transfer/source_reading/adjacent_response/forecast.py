"""Predict two individual free flights from a separately realized source turn."""
from collections import Counter
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "forecast.py"))
PAIR = (12, 14)
DOSES = (95, 97)
ORDERS = (PAIR, PAIR[::-1])


def edges(walk):
    return Counter(zip(walk, walk[1:]))


def readings(walk, depths):
    """Shell crossings and signed changes of contact-depth increment at through events."""
    crossings, turns = {}, Counter()
    for u, v in zip(walk, walk[1:]):
        a, b = depths[u], depths[v]
        assert abs(a-b) <= 1
        if a != b:
            count = crossings.setdefault(str(max(a, b)), [0, 0])
            count[int(b < a)] += 1
    for before, here, after in zip(walk, walk[1:], walk[2:]):
        turns[str(depths[here])] += depths[before] - 2 * depths[here] + depths[after]
    return dict(steps=len(walk)-1, terminal=walk[-1], crossings=crossings, turns=dict(turns))


def split(response, order, endpoints, doors, roster):
    """Order the independently reconstructed edges. Only their measured terminal deficits stop a walk."""
    remaining = response.copy()
    vacant = set(endpoints)
    phase = doors.copy()
    result = {}
    for donor in order:
        walk = [donor]
        while walk[-1] not in vacant:
            u = walk[-1]
            v = roster[u][0][phase[u]]
            assert remaining[u,v] > 0
            remaining[u,v] -= 1
            phase[u] = (phase[u] + 1) % 3
            walk.append(v)
        vacant.remove(walk[-1])
        result[str(donor)] = walk
    assert not vacant and not +remaining
    return result


def inputs():
    data, roster, opening_stock, opening_hand = F["calibration"]()
    old = F["BASE"]["load_file"](HERE.parent / "books.json.gz")
    for u, doors in old["roster"].items():
        u = int(u)
        assert u not in roster or roster[u] == doors
        roster[u] = doors
    contacts = F["BASE"]["load_file"](F["FREE"] / "contacts.json.gz")["202/1477"]
    depths = F["P"]["FREE_READ"]["ranges"](5, {int(u): v for u,v in contacts.items()}, data["sink"])
    return data, roster, opening_stock, opening_hand, old, depths


def make():
    data, roster, _, opening_hand, old, depths = inputs()
    assert set(roster[5][0]) == {0, *PAIR}
    result = {}
    for q in DOSES:
        def archive(n):
            p = data["panels"][str(n)]
            return p["source"], p["trials"][F["WEAK"]]["books"]
        def count(tape):
            return F["BASE"]["tickets"](tape, roster, data["sink"])[0]
        baseline = old["books"][str(q)]["flights"]["0"]
        turns = sum(map(count, archive(q+3)), Counter())
        for tape in (*archive(q), baseline):
            turns.subtract(count(tape))
        turns.subtract({(5,u):1 for u in roster[5][0]})
        assert all(n >= 0 for n in turns.values())
        response = +turns
        # Two one-unit grants. A cleared home has room for at most one new holding.
        added_holdings = Counter(PAIR)
        for (u,v),n in response.items():
            added_holdings[u] -= n
            added_holdings[v] += n
        assert set(added_holdings.values()) <= {0,1} and sum(added_holdings.values()) == 2
        terminals = sorted((+added_holdings).keys())
        assert data["sink"] not in terminals
        # Advance only the previously registered local ready-door words.
        phase = opening_hand.copy()
        for tape in (*archive(q), baseline):
            for key, tokens in tape.items():
                u = int(key)
                for token in bytes.fromhex(tokens):
                    if token < 3:
                        assert phase[u] == token
                        phase[u] = (token+1) % 3
        orders = {}
        for order in ORDERS:
            paths = split(response, order, terminals, phase, roster)
            orders["-".join(map(str,order))] = {
                k: dict(walk=walk, **readings(walk, depths)) for k, walk in paths.items()
            }
        result[str(q)] = dict(ends=terminals, directed=[[u,v,n] for (u,v),n in sorted(response.items())],
                              orders=orders)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--freeze"]):
        raise SystemExit("Enable assertions. Use --freeze only to create a new forecast.")
    prediction = make()
    raw = json.dumps(prediction, sort_keys=True, separators=(",",":"))+"\n"
    path = HERE / "forecast.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            out.write(raw)
    assert path.read_text() == raw
    for q,row in prediction.items():
        print(q, "transfers", sum(n for _,_,n in row["directed"]), "terminals", row["ends"])
