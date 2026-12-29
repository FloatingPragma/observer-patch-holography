"""Rebuild the signed face, two local reference readings and independent work prices."""

from collections import Counter, defaultdict
import gzip
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
FACE = (237, 238, 235, 250, 255, 248)
C, J = 237, 170
KINDS = ("via390", "via1640", "local", "vacant", "unmarked")
REVIEWERS = ((212, 235), (252, 255))


class Ledger:
    def __init__(self, events, source):
        self.credits, self.debits = Counter(), Counter()
        self.labels = defaultdict(int)
        if source is not None:
            self.labels[source] = 1
        self.words = defaultdict(list)
        for u, v, issue, receipt in events:
            self.apply(u, v, issue, receipt)

    def apply(self, u, v, issue, receipt):
        assert issue // 8 == receipt // 8 == self.labels[u]
        self.credits[v] += 1
        self.debits[u] += 1
        self.labels[v] |= self.labels[u]
        self.words[u].append(issue)
        self.words[v].append(receipt)

    def ticket(self, t, chart):
        a, b, out, got, di, ci = t
        u, v = int(a), int(b)
        assert chart[u][0][out % 8] == v and chart[v][1][got % 8 - 3] == u
        assert out % 8 < 3 and got % 8 in range(3, 6)
        self.apply(u, v, out, got)
        assert (di, ci) == (self.debits[u], self.credits[v])
        return u, v, out % 8


def face_value(tickets, chart, events, source):
    state = Ledger(events, source)
    value = 0
    for i, (expected, t) in enumerate(zip(FACE, tickets, strict=True)):
        u, v, door = state.ticket(t, chart)
        assert u == expected
        left = chart[u][0].index(FACE[i - 1])
        right = chart[u][0].index(FACE[(i + 1) % 6])
        value += int(left < door) - int(right < door)
    return value


def verify():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    chart = {int(u): v for u, v in data["chart"].items()}
    assert len(data["rows"]) == 80 and len(data["mounts"]) == 20
    price, views = {}, {}
    for kind, direction, outlet in product(KINDS, (-1, 1), (J, 238)):
        key = f"{kind}/{direction}/{outlet}"
        record = data["mounts"][key]
        path = old["paths"][int(kind == "via1640")]
        source = {"unmarked": None, "local": J}.get(kind, 158)
        prefix = record["prefix"]
        if kind == "vacant":
            assert not prefix
        elif kind == "local":
            assert prefix == [
                [J, C, 8 + chart[J][0].index(C), 11 + chart[C][1].index(J)]
            ]
        else:
            assert (
                prefix
                == old["results"][f"{path[2]}/1/1/{int(kind != 'unmarked')}"]["events"]
            )
        initial = face_value(record["before"], chart, prefix, source)
        for m in range(4):
            row = data["rows"][f"{key}/{m}"]
            stimulus = row["stimulus"]
            route = [FACE[direction * k] for k in range(m, -1, -1)]
            assert [(u, v) for u, v, _, _ in stimulus] == list(zip(route, route[1:]))
            for u, v, b, c in stimulus:
                assert chart[u][0].index(v) == b and chart[v][1].index(u) + 3 == c
            events = prefix + stimulus
            last = face_value(row["after"], chart, events, source)
            assert last - initial == direction * m
            charge = Ledger(events, source)
            assert bytes(charge.words[C]).hex() == row["book"]

            # The first true bid must buy the advertised task from 237.
            assert len(row["bids"]) == 3
            cost = next(i for i, t in enumerate(row["bids"]) if t is not None)
            for i, t in enumerate(row["bids"]):
                assert (t is not None) == (i >= cost)
                if t is not None:
                    assert Ledger(events, source).ticket(t, chart)[:2] == (C, outlet)
            assert cost == 2 - int(kind != "vacant") - int(m > 0)
            price[kind, direction, outlet, m] = cost
            observer = Ledger(events, source)
            for (pilot, station), t in zip(REVIEWERS, row["closing"], strict=True):
                assert observer.ticket(t, chart)[:2] == (pilot, station)
                assert (
                    bytes(observer.words[station]).hex() == row["reports"][str(station)]
                )
            if m:
                field_sign = (
                    1 if chart[C][1][charge.words[C][-1] % 8 - 3] == 238 else -1
                )
                assert field_sign == direction
                inner = FACE[direction * 2]
                # Use the paid-event sequence BEFORE that observer's own closing pilot.
                prior = observer.words[inner][:-1]
                assert [v % 8 < 3 for v in prior] == [[], [True], [False, True]][m - 1]
                assert not observer.words[FACE[-direction * 2]][:-1]
                assert 1 + len(prior) == m
                views[kind, direction, outlet, m] = (
                    row["book"],
                    tuple(tuple(t) if t is not None else None for t in row["bids"]),
                )
    for direction, outlet in product((-1, 1), (J, 238)):
        for kind in KINDS:
            one, two, three = [views[kind, direction, outlet, m] for m in (1, 2, 3)]
            assert one[0] == two[0] == three[0] and two == three
            if (direction, outlet) == (1, 238):
                for early, late in zip(one[1], two[1]):
                    if early is not None:
                        assert early[:-1] == late[:-1] and late[-1] == early[-1] + 1
            else:
                assert one == two
            for m in range(4):
                assert price[kind, direction, outlet, m] - price[
                    "vacant", direction, outlet, m
                ] == -int(kind != "vacant")
        for m in (1, 2, 3):
            assert (
                views["via390", direction, outlet, m]
                == views["via1640", direction, outlet, m]
            )
            # The payee can have a different absolute scientific credit after
            # the local substitute. The catcher's word and successful issue match.
            true, bids = views["via390", direction, outlet, m]
            local, duplicate = views["local", direction, outlet, m]
            assert true == local and bids[0][:5] == duplicate[0][:5]
    detours = json.loads(gzip.decompress((HERE / "detours.json.gz").read_bytes()))
    assert len(detours["rows"]) == 6
    surveyed = {int(k): v for k, v in detours["chart"].items()}
    for kind, direction in product(("via1640", "local", "vacant"), (-1, 1)):
        k = f"{kind}/{direction}/{J}"
        long = detours["rows"][k + "/13"]
        start = detours["mounts"][k]
        prefix = start["prefix"]
        assert prefix == data["mounts"][k]["prefix"]
        source = J if kind == "local" else 158
        e = long["stimulus"]
        assert len(e) == 13 and e[0][0] == 250 and e[-1][:2] == [FACE[direction], C]
        assert all(a[1] == b[0] for a, b in zip(e, e[1:]))
        assert len({x[0] for x in e} | {C}) == 14
        forward = set(zip(FACE, FACE[1:] + FACE[:1], strict=True))
        assert sum((u, v) in forward for u, v, _, _ in e) == 1
        assert sum((v, u) in forward for u, v, _, _ in e) == 1
        for u, v, b, c in e:
            assert surveyed[u][0].index(v) == b and surveyed[v][1].index(u) + 3 == c
        assert face_value(start["before"], surveyed, prefix, source) == 0
        assert face_value(long["after"], surveyed, prefix + e, source) == 0
        # Both turned and detoured preparations have the same recovered work.
        # Preserve the payee's actual credit when comparing complete bid tickets.
        short = data["rows"][k + "/3"]
        assert long["book"] == short["book"] and long["bids"] == short["bids"]
        assert long["book"] == bytes(Ledger(prefix + e, source).words[C]).hex()
        for t in long["bids"]:
            if t is not None:
                assert Ledger(prefix + e, source).ticket(t, surveyed)[:2] == (C, J)
    print(
        "Two 13-contact routes from 250 give paid face scores 0 before and after and deliver opposite final inlets."
    )
    print(
        "80 settings. Both reviewers and 237 identify signed face changes −3 through +3."
    )
    print(
        "Every incident pulse changes the task price by one grant. The target advantage is one at every exposure."
    )
    print(
        "The outside task ties at all three magnitudes. Returning through 238 resolves one from two contacts on the positive drive; two and three still tie."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
