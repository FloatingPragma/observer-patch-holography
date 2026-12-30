"""Separate the actual Level 3 first-ring programme from its two remote drives."""

import argparse
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
RETURN = run_path(str(HERE.parent / "returns.py"))
THREE = RETURN["LAB"]
READER = run_path(str(HERE.parent / "three_read.py"))
Ring = READER["LAB"]["Ring"]
CENTRAL, IDENTITY = "BAABBBBBBAABAA", "BBBAAAABBBABBA"


class PaidRing(Ring):
    def flight(self, digit):
        i = int(digit)
        deposit = self.book.pay(self.ring[i], self.rim)
        if self.book.in_drive:
            self.book.grants[self.ring[0]].append(str(i))
        return self.rim.index(deposit)


class Trial:
    def __init__(self, mesh, mount):
        self.mesh, self.mount = mesh, mount
        b = self.bank = THREE["Settlement"](mesh).advance()
        assert b.settled and not (b.credit + b.debit).any()
        # Allocation only. Only the listed apparatus may issue or receive.
        capacity = np.zeros(mesh.sink + 1, dtype=np.int64)
        capacity[list(mount["roster"])] = 16384
        b.start = np.r_[np.int64(0), capacity.cumsum()]
        b.tape = np.zeros(int(b.start[-1]), dtype=np.uint8)
        b.front = np.zeros((2, 16384), dtype=np.int64)
        self.view = THREE["View"](*(getattr(b, k).ctypes.data for k in THREE["FIELDS"]))
        self.roster, self.sent, self.stops = mount["roster"], b.debit, []
        self.rings = [
            PaidRing(self, ring, rim)
            for (ring, _), rim in zip(mount["layout"], mount["rims"], strict=True)
        ]
        self.grants = {ring.ring[0]: [] for ring in self.rings}
        self.in_drive = False
        self.funded = self.collected = 0
        self.requests = []
        for _ in range(3):
            self.rings[0].stop("2")
        for r, digits in zip(self.rings[1:], ("02234", "022345"), strict=True):
            for d in digits:
                r.flight(d)
        self.opening_dose = (self.funded, int(self.sent.sum()))
        self.in_drive = True

    def pay(self, u, pockets, amount=1):
        b = self.bank
        b.stock[u] += amount
        self.funded += amount
        b.progress[1] = 0
        assert (
            THREE["native"]().advance(
                ctypes.byref(self.view),
                self.mesh.sink,
                self.mesh.bea,
                b.front.shape[1],
                0,
                -1,
            )
            == 0
        )
        assert b.settled and b.stock[pockets].sum() == amount
        occupied = [int(v) for v in pockets if b.stock[v]]
        b.stock[pockets] = 0
        self.collected += amount
        if amount == 1:
            assert len(occupied) == 1
            return occupied[0]
        assert amount == 3 and set(occupied) == set(pockets)

    def mark(self, pilots):
        for p in pilots:
            self.pay(p, self.mesh.near[p], 3)

    def source(self, word, connected):
        ring = self.rings[0]
        for letter in word:
            if letter == "A":
                ring.stop("2")
                continue
            assert letter == "B"
            sites = [ring.rim[i] for i in (0, 3)]
            start = [len(self.bank.words(u)) for u in sites]
            self.mark(self.mount["pilots"])
            for d in "301542":
                ring.flight(d)
                self.mark(self.mount["pilots"])
            readings = []
            for u, i, n in zip(sites, (0, 3), start, strict=True):
                book = self.bank.words(u)[n:].tolist()
                work = 3 + self.mesh.priority[u].tolist().index(ring.ring[i])
                assert len(book) == 8 and book.count(work) == 1
                readings.append(book.index(work))
            a, b = readings
            request = "U" * ((a + b - 1) % 3) + "V" * ((a - b + 1) % 3)
            self.requests.append([a, b, request])
            ring.stop("5")
            if connected:
                for c in request:
                    for remote in self.rings[1:]:
                        remote.blocks(c)

    def remote_replay(self, streams):
        for ring, digits in zip(self.rings[1:], streams, strict=True):
            for d in digits:
                ring.flight(d)

    def finish(self):
        self.in_drive = False
        dose = [
            self.funded - self.opening_dose[0],
            int(self.sent.sum()) - self.opening_dose[1],
        ]
        for j, (ring, paths) in enumerate(self.mount["layout"]):
            rim = self.mount["rims"][j]
            active = [rim[i] for i, _, _ in paths]
            assert not self.bank.stock[active].any()
            self.bank.stock[active] = 1
            self.funded += len(active)
            ports = [v for _, v, _ in paths] + [v for v in rim if v not in active]
            pilots = [p for _, _, p in paths]
            self.mark(pilots)
            for d in "103245" if j else "012345":
                self.pay(ring[int(d)], ports)
                self.mark(pilots)
        assert (
            self.mesh.stock.sum() + self.funded
            == self.bank.stock.sum() + self.collected
        )
        books = {
            int(u): self.bank.words(u).tobytes().hex()
            for u in np.flatnonzero(self.bank.credit + self.bank.debit)
        }
        return dict(
            books=books,
            driveDose=dose,
            requests=self.requests,
            driveGrants=["".join(self.grants[r.ring[0]]) for r in self.rings],
        )


def acquire():
    mesh, mount = THREE["build"](
        opposite=True, level=3, layout=RETURN["LAYOUT"], counters=(512, 159)
    )
    words = {"idle": "", "central": CENTRAL, "identity": IDENTITY, "twice": CENTRAL * 2}
    cases = {}

    def run(label, source, connected, tapes=()):
        trial = Trial(mesh, mount)
        trial.source(words[source], connected)
        for tape in tapes:
            trial.remote_replay(cases[tape]["driveGrants"][1:])
        case = trial.finish()
        case.update(source=source, feedback=connected, replay=list(tapes))
        cases[label] = case
        return case

    for name in words:
        case = run(name, name, True)
        check = THREE["run"](mesh, mount, words[name], False, (0, 0))
        assert case["books"] == check["books"]
    for name in ("central", "identity"):
        run(name + "-off", name, False)
        run("idle-" + name, "idle", False, [name])
        for tape in ("central", "identity"):
            run(name + "-" + tape, name, False, [tape])
    run("idle-twice", "idle", False, ["twice"])
    run("idle-repeat", "idle", False, ["central", "central"])
    return dict(mount=mount, words=words, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if args.record:
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "14 Level 3 crossovers checked; the four live calibrations match the original controller."
    )
