"""Physically retain two paid arrivals, then interrogate the fresh products on matched forks."""

from copy import deepcopy
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
api = run_path(str(HERE.parent / "acquire.py"))
guard = run_path(str(HERE.parent / "guard.py"))
labels = "CWMJKLRT"
leaves = {"W": 32674377, "R": 33360993}
branches = ("none", "W", "R", "WR", "replacement")
sources = ("B", "U", "D", "local")


class Session:
    def __init__(self, mount):
        self.m = mount
        self.pockets = [i for i in mount.all.values() if i not in mount.working[:8]]
        self.outside = [i for i in self.pockets if i not in mount.working[8:]]
        stock = mount.mesh.stock.copy()
        stock[mount.working[8:]] = 0
        hand = np.zeros_like(mount.mesh.hand)
        hand[mount.working] = mount.start
        self.b = (
            api["P"].Settlement(replace(mount.mesh, stock=stock, hand=hand)).advance()
        )
        capacity = np.zeros(mount.mesh.sink + 1, dtype=np.int64)
        capacity[list(mount.all.values())] = 2**19
        self.b.start = np.r_[np.int64(0), capacity.cumsum()]
        self.b.tape = np.zeros(int(self.b.start[-1]), np.uint8)
        self.b.front = np.zeros((2, 128), dtype=np.int64)
        self.attach()

    def attach(self):
        self.view = api["View"](
            *(getattr(self.b, k).ctypes.data for k in api["FIELDS"])
        )
        self.step = api["native"]().advance

    def fork(self):
        clone = object.__new__(Session)
        clone.m, clone.pockets, clone.outside = self.m, self.pockets, self.outside
        clone.b = deepcopy(self.b)
        clone.attach()
        return clone

    def buy(self, i):
        self.b.stock[i] += 1
        self.b.progress[1] = 0
        assert (
            self.step(
                ctypes.byref(self.view),
                self.m.mesh.sink,
                self.m.mesh.bea,
                self.b.front.shape[1],
                0,
                -1,
            )
            == 0
            and self.b.settled
        )

    def mark(self):
        return self.b.credit + self.b.debit

    def books(self, mark):
        return {
            u: self.b.words(i)[int(mark[i]) :].tobytes().hex()
            for u, i in self.m.all.items()
        }

    def capture(self, case, source):
        m, b = self.m, self.b
        before = self.mark()
        for k in labels:
            self.buy(m.all[m.sites[k]])
            assert b.stock[self.pockets].sum() == 1
            b.stock[self.pockets] = 0
        self.match(case["setup"], before)
        held = {k: m.all[u] for k, u in leaves.items()}
        if source == "local":
            for i in held.values():
                b.stock[i] += 1
            return {}
        old = case["shots"][source]
        mark = self.mark()
        last = {
            k: int(b.credit[i]) + len(bytes.fromhex(old["books"][str(leaves[k])]))
            for k, i in held.items()
        }
        epochs = {}
        payment = 0
        for _ in range(old["repetitions"]):
            for k in old["recipe"]:
                payment += 1
                self.buy(m.all[m.sites[k]])
                b.stock[self.outside] = 0
                for name, i in held.items():
                    if b.credit[i] < last[name]:
                        b.stock[i] = 0
                    elif name not in epochs:
                        assert b.credit[i] == last[name] and b.stock[i] == 1
                        epochs[name] = [payment, int(b.credit[i])]
                    else:
                        assert b.credit[i] == last[name] and b.stock[i] == 1
        assert set(epochs) == set(held)
        self.match(old, mark)
        return epochs

    def match(self, expected, mark):
        measured = self.books(mark)
        assert {str(u): s for u, s in measured.items() if s} == {
            k: s for k, s in expected["books"].items() if s
        }

    def select(self, branch):
        for name, u in leaves.items():
            i = self.m.all[u]
            assert self.b.stock[i] == 1
            if branch == "replacement" or name not in branch:
                self.b.stock[i] -= 1
            if branch == "replacement":
                self.b.stock[i] += 1

    def price(self, u):
        start = self.mark()
        i = self.m.all[u]
        for price in (1, 2):
            self.buy(i)
            if self.b.debit[i] + self.b.credit[i] > start[i]:
                return dict(price=price, books=self.books(start))
        raise AssertionError("Two grants must buy the first job")

    def interrogate(self, probe):
        m, b = self.m, self.b
        active = list(m.working[:8]) + [
            m.all[u] for u in leaves.values() if b.stock[m.all[u]]
        ]
        pockets = [i for i in self.pockets if i not in active]
        initial = b.stock.copy()
        mark = self.mark()
        visited = {}
        first = None
        for j in range(100001):
            signature = tuple(b.hand[active])
            if signature in visited:
                start = visited[signature]
                assert first is not None
                return dict(first=first, start=start, stop=j, books=self.books(mark))
            visited[signature] = j
            self.buy(m.all[m.sites[probe]])
            assert b.stock[pockets].sum() == 1
            b.stock[pockets] = 0
            assert np.array_equal(b.stock, initial)
            if j == 0:
                first = {u: s for u, s in self.books(mark).items() if s}
        raise RuntimeError("No returning cycle")


def acquire():
    prior = api["old"]["r"]["load"](HERE.parents[2] / "books.json.gz")
    eight = guard["archive"](HERE.parent / "books.json.gz")["eight"]
    m = api["Mount"](True, "pulse", prior, second=("W", leaves["W"]))
    evidence = dict(sites=m.sites, priority=m.roster, sources={}, branches={})
    for source in sources:
        s = Session(m)
        cuts = s.capture(eight, source)
        evidence["sources"][source] = cuts
        for branch in branches:
            arm = s.fork()
            arm.select(branch)
            prices = {k: arm.fork().price(u) for k, u in leaves.items()}
            probes = {k: arm.fork().interrogate(k) for k in "LT"}
            result = dict(prices=prices, probes=probes)
            if source == "B":
                evidence["branches"][branch] = result
            else:
                assert result == evidence["branches"][branch]
        print("matched probe forks", source, flush=True)
    return evidence


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates the archive")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
