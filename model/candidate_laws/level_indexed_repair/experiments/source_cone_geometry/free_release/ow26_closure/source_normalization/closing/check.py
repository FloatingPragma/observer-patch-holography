"""Close the same working job and next door on a donor-paid source and blank."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "read.py"))
SHELL = P["SHELL"]
PANEL = P["load"](P["HERE"] / "books.json.gz")
FORECAST = P["load"](SHELL / "forecast.json.gz")
ROSTER = FORECAST["rosters"]
HOMES = PANEL["homes"]
LAYERS = P["load"](SHELL / "books.json.gz")["layers"]
INSIDE = sorted(sum(LAYERS[:-1], []))
RIM = sorted(LAYERS[-1])
PATCH = INSIDE + RIM
TURNS = json.loads((HERE / "turns.json").read_text())
DIGEST = "3368015524937e1088bcab38311ea42fdc20be80a93d073ec18a263e323c4e32"


def script(name):
    hand = Counter(dict(zip(PATCH, TURNS[name], strict=True)))
    difference = Counter()
    for u, count in hand.items():
        difference[u] += 3 * count
        for v in ROSTER[str(u)]["doors"]:
            difference[v] -= count
    assert {i: difference[i] for i in INSIDE if difference[i]} == dict.fromkeys(
        HOMES, 1
    )
    difference.subtract(HOMES)
    assert sum(difference.values()) == -3
    return hand, +difference, -difference


def bids():
    for key in sorted(TURNS):
        _, s, b = script(key)
        yield key, True, s
        yield key, False, b
        if key == "same":
            control = b.copy()
            control[16] -= 1
            control[48] += 1
            assert min(control.values()) >= 0
            yield "move", False, control


def capture(width, reverse):
    import numpy as np

    source = run_path(str(HERE.parent / "acquire.py"))["SHELL"]
    rig = source["prepare"](width)
    from continuation import advance_reserved, reserve

    mesh = rig["mesh"]
    loc = rig["loc"]
    local = {}

    def record(start, end):
        old = start.credit + start.debit
        new = end.credit + end.debit
        assert end.stock[mesh.sink] == start.stock[mesh.sink]
        assert end.settled and new[mesh.sink] == old[mesh.sink]
        result = {}
        for i in np.flatnonzero(new > old):
            k = int(i)
            u = 2 * mesh.names[k // 2] + k % 2
            incoming = [
                2 * mesh.names[int(j) // 2] + int(j) % 2
                for j in mesh.priority[k]
                if j >= 0
            ]
            roster = ROSTER[str(u)]
            assert list(source["RIG"]["chart"](u)) == roster["doors"]
            if incoming != roster["incoming"]:
                assert set(incoming) < set(roster["incoming"])
                assert local.setdefault(str(u), incoming) == incoming
            result[str(u)] = end.words(k)[int(old[k]) : int(new[k])].tobytes().hex()
        return result

    out = {}
    for key, paid, grants in bids():
        bank, formation = rig["source_bank"]([2] * 3 if paid else [])
        assert formation == PANEL["cases"]["paid" if paid else "blank"]["formation"]
        jobs = [loc(h) for h in sorted(grants) for _ in range(grants[h])]
        end = reserve(bank, jobs)
        advance_reserved(end, jobs, reverse=reverse)
        take = record(bank, end)
        test = reserve(end, [loc(2)])
        advance_reserved(test, [loc(2)], reverse=reverse)
        follow = record(end, test)
        row = [take, follow]
        if key in ("same", "move"):
            for sponsor in (7, 25):
                cp = reserve(end, [loc(sponsor)])
                advance_reserved(cp, [loc(sponsor)], reverse=reverse)
                row.append(record(end, cp))
        out[key + ("/paid" if paid else "/blank")] = row
    return dict(cases=out, slots=local)


def acquire():
    base = {}
    for width in (10, 14):
        base[str(width)] = capture(width, False)
        assert base[str(width)] == capture(width, True)
    return json.dumps(base, sort_keys=True, separators=(",", ":")).encode()


def normalize(panel):
    slots = panel["slots"]

    def convert(words):
        fixed = dict(words)
        for k in slots.keys() & words.keys():
            old = slots[k]
            new = ROSTER[k]["incoming"]
            assert set(old) < set(new)
            a = bytes.fromhex(words[k])
            assert all(0 <= b < 6 for b in a)
            fixed[k] = bytes(b if b < 3 else 3 + new.index(old[b - 3]) for b in a).hex()
        return fixed

    return {k: [convert(w) for w in windows] for k, windows in panel["cases"].items()}


def read():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    cases = normalize(data["14"])
    assert not data["14"]["slots"] and len(data["10"]["slots"]) == 4
    assert normalize(data["10"]) == cases
    return cases


def ledger(words):
    # Every payment has a matched receipt. In these books each payload is zero.
    assert all(b < 6 for s in words.values() for b in bytes.fromhex(s))
    journal = P["ledger"](words, ROSTER)
    sent = Counter({u: len(row) for u, row in journal.items()})
    seen = Counter(v for row in journal.values() for v in row)
    return journal, sent, seen


def survey():
    turns = {}
    occupied = {}
    for name, rows in FORECAST["calibration"].items():
        v = int(name)
        t = ledger(rows["4"])[0][v]
        assert len(t) == 3 and set(t) == set(ROSTER[name]["doors"])
        paid = ledger(rows["3"])[0][v]
        assert len(paid) in (2, 3) and t[: len(paid)] == paid
        turns[v] = t
        occupied[v] = len(paid) - 2
    assert {v for v in INSIDE if not occupied[v]} == set(HOMES)
    assert len(INSIDE) == 47 and len(RIM) == 21 and len(turns) == 319
    known = set(RIM) | {v for u in RIM for v in turns[u] if v not in INSIDE}
    assert len(known) == 47
    assert all(set(turns[u]) <= known | set(INSIDE) for u in PATCH)
    for i, number in enumerate((13, 10, 12, 8, 3, 1), 1):
        new = set()
        for u in known & set(PATCH):
            left = set(turns[u]) - known
            if len(left) == 1:
                new.update(left)
        assert len(new) == number
        known.update(new)
        if i == 5:
            assert set(HOMES) <= known
    assert known >= set(PATCH)
    return turns, occupied


def predict(turns, initial, paid, grants, origin):
    # Stage the budget on the measured blank. Only one surplus moves at a time.
    stock = Counter(initial)
    if paid:
        stock.update(HOMES)
    count = Counter()

    def add(u):
        path = {}
        while stock[u]:
            v = turns[u][count[u] % 3]
            count[u] += 1
            path.setdefault(u, []).append(v)
            u = v
        stock[u] = 1
        path.setdefault(u, [])
        return path, u

    for h in sorted(grants):
        for _ in range(grants[h]):
            add(h)
    path, terminal = add(origin)
    assert str(terminal).endswith("364218" if origin == 7 else "576117")
    return path


def check():
    turns, initial = survey()
    books = read()
    start = PANEL["cases"]["paid"]["formation"]
    journal, orders, arrivals = ledger(start)
    assert orders[2] == orders.total() == 3 and arrivals == Counter(HOMES)
    assert journal[2] == turns[2]
    history = {}
    endpoints = {}
    activity = {}
    lifetime = {}
    for name, paid, grants in bids():
        row = name + ("/paid" if paid else "/blank")
        window, continuation, *held = books[row]
        journal, sent, heard = ledger(window)
        endpoint = {}
        assert (set(window) | set(continuation)) <= FORECAST["calibration"].keys()
        assert set(grants) <= set(initial) - set(INSIDE)
        follow, nextsent, nextheard = ledger(continuation)
        for u, cycle in turns.items():
            balance = (
                initial[u] + int(paid and u in HOMES) + grants[u] + heard[u] - sent[u]
            )
            assert balance in (0, 1)
            assert balance + int(u == 2) + nextheard[u] - nextsent[u] in (0, 1)
            jobs = journal.get(u, []) + follow.get(u, [])
            assert jobs == [cycle[i % 3] for i in range(len(jobs))]
            endpoint[u] = (2 - balance, cycle[sent[u] % 3])
        if name in ("same", "move"):
            assert len(held) == 2
            for origin, measured in zip((7, 25), held, strict=True):
                result = predict(turns, initial, paid, grants, origin)
                assert ledger(measured)[0] == result
                assert len(measured) > 0
        else:
            assert not held
        endpoints[row] = endpoint
        activity[row] = sent
        lifetime[row] = heard + (arrivals if paid else Counter())
        # Count the prior formation as well as this path. The earlier priming
        # and common infill were silent. A grant at 2 increments H by one.
        holding = 2 - endpoint[2][0]
        debit = sent[2] + (orders[2] if paid else 0)
        credit = lifetime[row][2]
        history[row] = holding + debit - credit
        assert history[row] == (4 if paid else 1)
        if name == "same":
            assert (holding, debit, credit) == ((1, 40, 37) if paid else (1, 34, 34))
        for caller, fresh in zip((2, 7, 25), [continuation, *held]):
            _, more, received = ledger(fresh)
            at_end = holding + int(caller == 2) + received[2] - more[2]
            assert at_end in (0, 1)
            assert at_end + (debit + more[2]) - (credit + received[2]) == history[
                row
            ] + int(caller == 2)
    assert endpoints.keys() == books.keys()
    comparison = {
        "same": (197, 200, 4181, 4181, 45, 28),
        "short": (134, 137, 1953, 1719, 33, 32),
        "other": (151, 154, 2587, 2593, 42, 29),
    }
    lane = {}
    for label, expected in comparison.items():
        a, b = label + "/paid", label + "/blank"
        diff, left, right = script(label)
        assert endpoints[a] == endpoints[b]
        assert history[a] - history[b] == 3
        assert all(activity[a][i] - activity[b][i] == 3 * diff[i] for i in turns)
        phase = {i: (lifetime[a][i] - lifetime[b][i]) % 3 == 0 for i in turns}
        assert all(phase[i] for i in INSIDE)
        assert books[a][1] == books[b][1]
        continuation, dispatch, _ = ledger(books[a][1])
        assert (
            left.total(),
            right.total(),
            activity[a].total(),
            activity[b].total(),
            dispatch.total(),
            sum(not ok for ok in phase.values()),
        ) == expected
        lane[label] = tuple(
            sum(activity[a][v] - activity[b][v] for v in turns if v % 2 == side)
            for side in (0, 1)
        )
        if label == "same":
            # Identical local continuation words preserve each observer's offset.
            # Use payer's receipt clock at issue and payee's clock at delivery.
            test = Counter(
                (phase[u], phase[v]) for u, row in continuation.items() for v in row
            )
            assert test == {
                (True, True): 34,
                (True, False): 5,
                (False, True): 5,
                (False, False): 1,
            }
            assert [lifetime[side][2] for side in (a, b)] == [37, 34]
            assert [lifetime[side][7] for side in (a, b)] == [37, 34]
            assert [lifetime[side][48] for side in (a, b)] == [26, 27]
    assert books["same/paid"][2:] == books["same/blank"][2:]
    for side, lengths in (("same/paid", [33, 18]), ("move/blank", [33, 106])):
        assert [ledger(w)[1].total() for w in books[side][2:]] == lengths
    control = endpoints["move/blank"]
    base = endpoints["same/blank"]
    assert all(control[u][0] == base[u][0] for u in turns)
    assert sum(control[u] != base[u] for u in turns) == 10
    assert ledger(books["move/blank"][1])[1].total() == 80
    assert lane == {"same": (-15, 15), "short": (123, 111), "other": (-24, 18)}
    assert (123 + 15) * (18 - 15) - (111 - 15) * (-24 + 15) == 1278
    print(
        "Three exterior purchases. Paid source saves three grants with all job prices and doors matched. Continuation 45 vs 80 on the moved bid."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire to repeat the purchases.")
    if sys.argv[1:]:
        assert sha256(acquire()).hexdigest() == DIGEST
    check()
