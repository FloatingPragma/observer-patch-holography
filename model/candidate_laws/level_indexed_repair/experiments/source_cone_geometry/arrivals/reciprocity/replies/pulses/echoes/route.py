"""Forecast a direct return and three detours from locally measured pulse words."""

from collections import Counter
from itertools import islice
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "read.py"))
G, R = C["G"], C["R"]
ARMS = G["ARMS"]


def period(path, q, doors):
    """Derive every directed payment in one orbit from the supplied cyclic order."""
    empty = (0,)*len(path)
    state = empty, empty
    step = R["P"]["step"]
    for _ in range(2*q):
        state, _ = step(path, state, doors)
    start, flow = state, []
    for _ in range(q):
        hands, stock = (dict(zip(path, part)) for part in state)
        sent = set()
        for lane in (0, 1):
            for u in path:
                if u % 2 != lane:
                    stock[u] += sum(v != 2560 and v not in path for v in doors[u])
                    continue
                for _ in range(min(3, stock[u])):
                    v = doors[u][hands[u]]
                    sent.add((u, v))
                    hands[u] = (hands[u]+1) % 3
                    stock[u] -= 1
                    if v in stock:
                        stock[v] += 1
        state, _ = step(path, state, doors)
        assert state == (tuple(hands.values()), tuple(stock.values()))
        flow.append(sent)
    assert state == start
    return flow


def learn(doors, calibration):
    """No internal trial records enter. Index by the next payment to each caller."""
    channels = {}
    for observer, templates in calibration.items():
        for payer, bits in templates.items():
            path, = (p for p in ARMS if payer in p)
            cycle = period(path, len(bits), doors)
            predicted = tuple(int((payer, observer) in sent) for sent in cycle)
            start, = (i for i in range(len(bits)) if predicted[i:]+predicted[:i] == bits)
            for u in path:
                channels[u] = observer, cycle[start:]+cycle[:start]
    return channels


def predict(route, k, channels, bridge=None):
    """Return the opposite clock's position and the home interval in measured steps.

    Integer indices here describe positions in the contact word. Each hop
    switches lanes. Waiting for the next dispatch keeps the same lane.
    """
    straight = G["MAIN"] if route[0] == G["MAIN"][0] else G["MAIN"][::-1]
    span = len(straight)-1
    crossing = straight.index(32)
    wait0 = 0 if bridge is None else bridge[straight[crossing+1]].index(True)
    origin = {route[0]: 0, route[-1]: span+2*wait0}

    def active(x, y, h):
        if x == 32 and bridge is not None:
            assert h >= crossing and (h-crossing) % 2 == 0
            paid = bridge[y][(h-crossing)//2]
            assert paid is not None
            return paid
        if x not in channels:
            return True
        reader, word = channels[x]
        # At an odd reader the first detector letter follows the next
        # even dispatch. At an even reader it follows this turn's odd one.
        j = (h-origin[reader]-reader % 2)//2
        return (x, y) in word[j % len(word)]

    h = 2*k
    waits = []
    for leg in (route, route[::-1]):
        for u, v in zip(leg, leg[1:]):
            w = next(i for i in range(3) if active(u, v, h+2*i))
            waits.append(w)
            h += 1+2*w
        if leg == route:
            away = (h-origin[route[-1]])//2
    return away, h//2-k, tuple(waits)


def index(books, count=G["TURNS"]):
    dispatch, incoming = {}, {}
    for u in books:
        blocks = list(islice(R["blocks"](books, u, True), count))
        dispatch[u] = [paid for _, paid in blocks]
        for j, (got, _) in enumerate(blocks):
            for t in got.values():
                incoming[t] = j
    return dispatch, incoming


def follow(leg, start, dispatch, incoming, shared):
    """Match the first available ticket at both ends of each contact."""
    j = start
    waits = []
    relay = None
    for u, v in zip(leg, leg[1:]):
        if u == 32:
            relay = j
        w = next(i for i in range(3) if v in dispatch[u][j+i])
        t = dispatch[u][j+w][v]
        assert t in shared
        waits.append(w)
        j = incoming[t]
    return t, j, tuple(waits), relay


def trace(route, start, dispatch, incoming, shared):
    _, turn, out, relay = follow(route, start, dispatch, incoming, shared)
    _, home, back, _ = follow(route[::-1], turn, dispatch, incoming, shared)
    return turn, home, out+back, relay


def duplicates(leg, start, dispatch, incoming, shared):
    """Give the decoder only whether the last two direct tickets coincide."""
    tickets = [follow(leg, start+j, dispatch, incoming, shared)[0] for j in range(121)]
    return tuple(a == b for a, b in zip(tickets, tickets[1:]))


def reconstruct(straight, forward, reverse):
    """Align the two trains at the relay using the direct registration alone."""
    crossing = straight.index(32)
    offset = len(straight)-1-crossing+int(forward[0])
    return {
        straight[crossing+1]: tuple(not b for b in forward),
        straight[crossing-1]: (None,)*offset + tuple(not b for b in reverse),
    }


def compare(books, shared, doors, cut, start, scores):
    dispatch, incoming = index(books)
    root = G["ANCHOR"]-1
    straight = G["MAIN"] if start == 197 else G["MAIN"][::-1]
    end = straight[-1]
    target, _, _, slot = trace(straight, root, dispatch, incoming, shared)
    origins = {start: root, end: target}
    bits, calibration, positions = {}, {}, {}
    for u, zero in origins.items():
        bits[u] = C["presence"](books[u], u, G["PAYERS"][u], G["TURNS"])
        calibration[u] = C["calibrate"](bits[u], zero)
        positions[u] = C["table"](calibration[u])
    channels = learn(doors, calibration)
    # This additional diagnostic knows the relay's actual later departures.
    relay = {v: tuple(v in paid for paid in dispatch[32][slot:]) for v in (193, 641)}
    forward = duplicates(straight, root, dispatch, incoming, shared)
    reverse = duplicates(straight[::-1], target, dispatch, incoming, shared)
    recovered = reconstruct(straight, forward, reverse)
    shifted = reconstruct(straight, forward[1:], reverse[1:])
    scores["shared_arrivals"] += sum(forward[:G["HOLD"]])
    for door, inferred in recovered.items():
        assert all(w is None or w == relay[door][j] for j, w in enumerate(inferred))

    def read(u, mark):
        return C["read"](bits[u], calibration[u], mark, positions[u])

    for k in range(1, G["HOLD"]+1):
        assert read(start, root+k) == k
        for arm in G["ROUTES"]:
            route = arm if start == 197 else arm[::-1]
            predicted = predict(route, k, channels)
            there, home, waits, _ = trace(route, root+k, dispatch, incoming, shared)
            delta = read(end, there)
            duration = (read(start, home)-k) % len(positions[start])
            assert (delta, duration) == (there-target, home-root-k)
            actual = delta, duration, waits
            straight_leg = route == straight
            group = ("cut" if cut else "full") + ("_direct" if straight_leg else "_detour")
            scores[group] += 1
            scores[group+"_away_miss"] += int(delta != predicted[0])
            scores[group+"_return_miss"] += int(duration != predicted[1])
            scores[group+"_wait_miss"] += int(waits != predicted[2])
            scores[group+"_length_miss"] += int(duration != len(route)-1)
            scores[group+"_times", duration] += 1
            if straight_leg:
                assert delta-forward[k]+forward[0] == k
            assert predict(route, k, channels, recovered) == actual
            misplaced = predict(route, k, channels, shifted)
            scores[group+"_shift_miss"] += int(misplaced != actual)
            scores[group+"_shift_return_miss"] += int(misplaced[1] != duration)
            if cut:
                assert predict(route, k, channels, relay) == actual
            else:
                assert predicted == actual


def check():
    scores = Counter()
    for row in C["archive"]():
        doors = {int(h): tuple(pair[0]) for h, pair in row["contacts"].items()}
        for trial in row["trials"]:
            if trial["drop"] == 214:
                continue
            books, shared = R["tickets"](row, trial)
            for u in G["ENDS"]:
                compare(books, shared, doors, trial["drop"] == 32, u, scores)
    return dict(scores)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
