"""Rebuild pair 0,1 only from the preceding local port words. Standard library only."""

from collections import defaultdict, deque
from dataclasses import dataclass, field
from hashlib import sha256
import argparse
import base64
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAIR = 3


@dataclass
class Home:
    labels: int
    doors: list
    words: bytes
    version: int = 0
    credit: int = 0
    sent: list = field(default_factory=lambda: [0, 0, 0])
    received: list = field(default_factory=lambda: [0, 0, 0])
    page: tuple | None = None
    first: dict | None = None


class View:
    def __init__(self, raw):
        self.ada, self.bea = raw["ada"], raw["bea"]
        self.homes = {
            int(h): Home(labels, doors, base64.b64decode(tape))
            for h, (labels, doors, tape) in raw["homes"].items()
        }
        self.air = {}
        self.offer = None
        self.ack = None
        self.endpoints = {self.ada: [], self.bea: []}
        self.direct = {self.ada: [], self.bea: []}

    def key(self, h):
        home = self.homes[h]
        op = home.words[home.version] & 7
        if op < 3:
            return None
        side = op - 3
        peer = home.doors[side]
        return peer, self.homes[peer].doors.index(h), 1 + home.received[side]

    def advance(self, h, expected):
        v = self.homes[h]
        word = v.words[v.version]
        v.version += 1
        op, labels = word & 7, word >> 3
        if op < 3:
            assert labels == v.labels
            v.sent[op] += 1
            contact = h, op, v.sent[op]
            # Freeze both the ordinary copy and Bea's last direct offer
            # on issuance, before any later receipt can change either.
            direct = h == self.bea and v.doors[op] == self.ada
            self.air[contact] = labels, v.page, self.offer if direct else None, v.credit
            return contact
        peer, _, serial = expected
        copied_labels, page, echoed, peer_credit = self.air[expected]
        assert labels == copied_labels
        side = op - 3
        v.received[side] += 1
        assert serial == v.received[side]
        v.credit += 1
        joined = v.labels | labels
        created = joined == PAIR and v.labels != PAIR
        if created:
            assert v.page is None
            v.page = h, v.credit
        elif v.page is None:
            v.page = page
        if v.first is None and v.page is not None:
            v.first = dict(
                at=v.credit,
                via=expected,
                writer=v.page,
                localSeal=created,
                packetLabels=labels,
            )
        v.labels = joined
        if h in self.endpoints:
            self.endpoints[h].append(
                dict(at=v.credit, fromContact=expected, labels=labels)
            )
        if (peer, h) not in ((self.ada, self.bea), (self.bea, self.ada)):
            return None
        self.direct[h].append(
            dict(
                at=v.credit,
                fromContact=expected,
                labels=labels,
                carried=page,
                echoOf=echoed[0] if echoed else None,
                peerCredit=peer_credit,
            )
        )
        if h == self.bea:
            self.offer = (page, expected, v.credit)
        elif echoed and echoed[0] and echoed[0] == v.page and self.ack is None:
            self.ack = dict(
                writer=echoed[0],
                offeredOn=echoed[1],
                beaReceiptCredit=echoed[2],
                returnedOn=expected,
                beaSendCredit=peer_credit,
                adaReceiptCredit=v.credit,
                packetLabels=labels,
            )
        return None

    def demand(self, cutoff):
        # Follow only predecessors of the next requested Ada mark. Stop
        # servicing a remote home the instant the missing contact is emitted.
        todo = [(self.ada, None)]
        while todo:
            h, target = todo[-1]
            if (
                target is None and self.homes[self.ada].credit == cutoff
            ) or target in self.air:
                todo.pop()
                continue
            need = self.key(h)
            if need is not None and need not in self.air:
                if any(x == need[0] for x, _ in todo):
                    raise ValueError("Cyclic or mismatched local books")
                todo.append((need[0], need))
            else:
                self.advance(h, need)

    def linearize(self, lifo):
        # All complete linear extensions of these *prefixes* are permitted.
        ready = deque(self.homes)
        waiting = defaultdict(list)
        while ready:
            h = ready.pop() if lifo else ready.popleft()
            v = self.homes[h]
            if v.version == len(v.words):
                continue
            need = self.key(h)
            if need is not None and need not in self.air:
                waiting[need].append(h)
                continue
            sent = self.advance(h, need)
            ready.extend(waiting.pop(sent, []))
            ready.append(h)
        assert not waiting and all(
            v.version == len(v.words) for v in self.homes.values()
        )

    def result(self):
        return dict(
            adaFirst=self.homes[self.ada].first,
            beaFirst=self.homes[self.bea].first,
            acknowledgement=self.ack,
        )

    def used(self):
        return dict(
            homes=sum(h.version > 0 for h in self.homes.values()),
            words=sum(h.version for h in self.homes.values()),
        )


def first_difference(left, right, fields):
    for a, b in zip(left, right):
        if any(a[k] != b[k] for k in fields):
            return [a, b]
    return None


def measure(label):
    data = (HERE / (label + ".json.gz")).read_bytes()
    raw = json.loads(gzip.decompress(data))
    cuts = {}
    for cutoff in (78, 79, 80, 81, raw["throughAdaCredit"]):
        view = View(raw)
        view.demand(cutoff)
        cuts[cutoff] = dict(ack=view.ack is not None, **view.used())
        if cutoff == 80:
            # Delete every unused word (including Ada 81 and 82) and every
            # unused home, then hand just this earlier cut to a fresh reader.
            prefix = {
                str(h): [
                    raw["homes"][str(h)][0],
                    v.doors,
                    base64.b64encode(v.words[: v.version]).decode(),
                ]
                for h, v in view.homes.items()
                if v.version
            }
            blinded = View({"ada": view.ada, "bea": view.bea, "homes": prefix})
            blinded.demand(cutoff)
            assert blinded.result() == view.result() and blinded.used() == view.used()
            assert all(v.version == len(v.words) for v in blinded.homes.values())
    result = view.result()
    for order in (False, True):
        independent = View(raw)
        independent.linearize(order)
        assert (
            independent.result() == result
            and independent.endpoints == view.endpoints
            and independent.direct == view.direct
            and independent.used() == view.used()
        )
    return dict(recordSHA256=sha256(data).hexdigest(), **result, cut=cuts), view


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    ordinary, a = measure("ordinary")
    reversed_priority, b = measure("reversed")
    comparisons = {}
    for h in (a.ada, a.bea):
        comparisons[h] = dict(
            firstArrival=first_difference(
                a.endpoints[h], b.endpoints[h], ["fromContact", "labels"]
            ),
            firstDifferentLabelAtSameCredit=first_difference(
                a.endpoints[h], b.endpoints[h], ["labels"]
            ),
            firstDirectReading=first_difference(
                a.direct[h],
                b.direct[h],
                ["at", "labels", "carried", "echoOf", "peerCredit"],
            ),
            firstDirectPacketContent=first_difference(
                a.direct[h], b.direct[h], ["labels", "carried", "echoOf"]
            ),
        )
    origin = (HERE / "ordinary.json.gz").read_bytes()
    raw = json.loads(gzip.decompress(origin))
    delta = (HERE / "writer.json.gz").read_bytes()
    changes = json.loads(gzip.decompress(delta))
    for h in changes["remove"]:
        del raw["homes"][h]
    raw["homes"].update(changes["replace"])
    remote = View(raw)
    remote.demand(raw["throughAdaCredit"])
    for h in (a.ada, a.bea):
        assert a.homes[h].words == remote.homes[h].words
    assert remote.ack["writer"] != a.ack["writer"]
    assert remote.ack["adaReceiptCredit"] == a.ack["adaReceiptCredit"]
    control = dict(
        deltaSHA256=sha256(delta).hexdigest(),
        updatedHomePrefixes=len(changes["replace"]),
        removedHomePrefixes=len(changes["remove"]),
        sameAdaAndBeaWords=True,
        **remote.result(),
    )
    out = dict(
        ordinary=ordinary,
        reversed=reversed_priority,
        compared=comparisons,
        singleWriterControl=control,
    )
    result = json.dumps(out, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.verify:
        assert path.read_text() == result
    else:
        path.write_text(result)
    print(ordinary["acknowledgement"], reversed_priority["acknowledgement"])


if __name__ == "__main__":
    main()
