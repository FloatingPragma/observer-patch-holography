"""Date the scientific departures and the echo using the caller's own signed book."""

from collections import defaultdict, deque
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
PI = HERE.parents[3]
MOTION = PI.parent / "source_cone_geometry/free_release/source_motion"


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def read_shot(row, a, motor):
    sent, received = defaultdict(list), defaultdict(list)
    science, caller, motor_in = {}, [], defaultdict(list)
    pages = {int(k): bytes.fromhex(p) for k, p in row["pages"].items()}
    for u, book in pages.items():
        entries = []
        credit, debit = row["origin"][str(u)]
        for byte in book:
            mark, code = divmod(byte, 8)
            if code < 3:
                v = row["doors"][str(u)][code]
                sent[u, v].append(mark)
                debit += 1
                event = ("sent", v)
                clock = bool(row["power"] and u == motor)
            else:
                assert code < 6
                v = row["priority"][str(u)][code - 3]
                received[v, u].append(mark)
                credit += 1
                event = ("received", v)
                clock = bool(row["power"] and v == motor)
                if clock:
                    motor_in[u].append((credit, debit))
            if u == a:
                caller.append((event, clock))
            if not clock:
                entries.append((event, mark))
        if entries:
            science[u] = deque(entries)
    assert dict(sent) == dict(received)
    if row["retired"]:
        taps = row["doors"][str(motor)]
        assert row["turns"] == list(range(3, len(row["retired"]) + 1, 3))
        for ordinal, (v, credit, debit, stock, sink) in enumerate(row["retired"]):
            # The paired motor intake and a science intake may be ordered either
            # way in the same visit. No recipient may issue before withdrawal.
            assert v == taps[ordinal % 3] and stock >= 1
            ticket, debits_then = motor_in[v][ordinal // 3]
            assert debits_then == debit and 0 <= credit - ticket <= 1
            if ordinal and ordinal % 3:
                assert sink == row["retired"][ordinal - 1][-1] + 1
        assert all(len(sent[motor, v]) == len(row["turns"]) for v in taps)
    return caller, science


def walk(science, a):
    path, marks = [a], []
    while science.get(path[-1]):
        prev = path[-1]
        (operation, v), mark = science[prev].popleft()
        assert operation == "sent"
        receipt, incoming = science[v].popleft()
        assert receipt == ("received", prev) and incoming == mark
        path.append(v)
        marks.append(mark)
    assert not any(science.values())
    return path, marks


def dates(caller, a, b):
    first, last = [j for j, ((op, _), _) in enumerate(caller) if op == "sent"]
    assert caller[first][0] == ("sent", b)
    [echo] = [j for j, (e, _) in enumerate(caller) if e == ("received", b)]
    assert first < echo < last
    return tuple(
        sum(is_clock for _, is_clock in caller[first + 1 : j]) for j in (echo, last)
    )


def main():
    records = load(HERE / "books.json.gz")
    opt = run_path(str(HERE.parent / "read.py"))
    optical = load(opt["OPT"] / "paired_star.json.gz")["trials"]
    grid = run_path(str(HERE.parent / "incident_burst/levels.py"))
    gravity = load(MOTION / "books.json.gz")["18"]
    flight = run_path(str(MOTION / "read.py"))["flight"]
    assert set(records) == {
        "gravity/blank",
        "gravity/direct",
        "gravity/C3",
        "optical/-1",
        "optical/1",
    }
    for name, dataset in records.items():
        family, arm = name.split("/")
        a, b, c, d = sites = dataset["sites"]
        motor = dataset["motor"]
        prefix = bytes.fromhex(dataset["prefix"])
        path = dataset["path"]
        assert len(prefix) == 2 * (len(path) - 1) and path[-1] == a
        if family == "optical":
            original = bytes.fromhex(optical[f"{arm}/flight"]["prefixes"]["at_D"])
            assert path[-2] == motor and path[0] == 1940 and original.startswith(prefix)
            assert len(path) - 1 == (48 - int(arm))
            outward = original[: len(prefix) + 6]
            trajectory = path + sites[1:]
            for u, v, out, inc in zip(
                trajectory[:-1],
                trajectory[1:],
                outward[::2],
                outward[1::2],
                strict=True,
            ):
                assert (
                    grid["peers"](u)[out % 8] == v
                    and grid["inbound"](v)[inc % 8 - 3] == u
                )
                assert out >> 3 == inc >> 3

        else:
            assert path[-2] == 0 and len(path) == 3
            shot = gravity["arms"][arm]["shots"][str(path[0])]
            natural = flight(path[0], shot["words"], gravity["roster"], shot["loss"])
            assert natural[:6] == path[:-1] + sites
            queues = {int(k): deque(bytes.fromhex(s)) for k, s in shot["words"].items()}
            joined = bytearray()
            for u, v in zip(natural[:5], natural[1:6], strict=True):
                joined.extend([queues[u].popleft(), queues[v].popleft()])
            outward = bytes(joined)
            assert outward[:-6] == prefix
        shots = dataset["shots"]
        measured = {}
        for label, row in shots.items():
            caller, science = read_shot(row, a, motor)
            if label == "unretired":
                assert not row["retired"]
                # A can pay again with no scientific receipt from the mirror.
                assert sum(e[0] == "sent" for e, _ in caller) == 2
                assert not any(e == ("received", b) for e, _ in caller)
                continue
            observed, marks = walk(science, a)
            assert list(zip(observed, observed[1:])) == [
                (u, v) for u, v, _ in row["route"]
            ]
            assert marks == [value >> 3 for _, _, value in row["route"]]
            if label in ("motor-only", "vacant"):
                assert observed == ([a] if label == "motor-only" else sites)
                assert len(row["turns"]) == 10
                continue
            arrival, departure = dates(caller, a, b)
            measured[label] = (arrival, departure)
            depth = int(label) if label in ("1", "2", "3") else 3
            if label == "natural":
                assert observed == natural[2:20] and departure == 8
            else:
                assert observed == sites[: depth + 1] + sites[:depth][::-1] + [0]
                expected = {"undriven": 0, "wait": 5}.get(label, depth)
                assert departure == expected
            if label == "3":
                # Every outbound science issue and matching receipt through D
                # retains the byte in the original gravity or optical book.
                for j, (u, v) in enumerate(zip(sites, sites[1:])):
                    _, _, word = row["route"][j]
                    inc = row["priority"][str(v)].index(u) + 3 + (word >> 3) * 8
                    assert [word, inc] == list(
                        outward[len(prefix) + 2 * j : len(prefix) + 2 * j + 2]
                    )
            if label == "wait":
                held, released = row["custody"]
                assert held[0] == "hold" and released[0] == "release"
                assert released[1:] == [held[1], held[2] + 2]
                assert row["route"] == shots["3"]["route"] == shots["undriven"]["route"]
        assert measured["first"] == (3, 3) and measured["last"] == (2, 3)
        assert [measured[str(i)][1] for i in (1, 2, 3)] == [1, 2, 3]
        print(
            f"{name}: A reads 1, 2, 3 ticks; held at B: 5; natural: {measured.get('natural', ('', 'unobserved'))[1]}."
        )


if __name__ == "__main__":
    assert __debug__
    main()
