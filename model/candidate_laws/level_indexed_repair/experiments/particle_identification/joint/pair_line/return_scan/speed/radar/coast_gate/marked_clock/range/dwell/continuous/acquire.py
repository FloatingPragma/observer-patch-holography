"""Send successive optical pilots down a common live marked-coast apparatus."""

from collections import defaultdict
from dataclasses import replace
from functools import lru_cache
from types import FunctionType
from pathlib import Path
from runpy import run_path
import ctypes
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
CLOCK = HERE.parents[2]
M = run_path(str(CLOCK / "acquire.py"))
BASE = M["BASE"]
W, V, J, X, S, H, PRE = [M[n] for n in ("W", "V", "J", "X", "S", "H", "PRE")]
PILOT = BASE["RADAR"]["PILOT"]
_, _, K, B, _ = PILOT
COAST = BASE["RADAR"]["SCIENCE"][3:]
R, NEXT = COAST[1:3]
MOTORS = (H, S, R)
TURNS = 60

cut = lru_cache(maxsize=1)(BASE["cut"])


class Bench:
    def __init__(self, width, sense, first):
        bank, self.ids = cut(width, sense, first)
        self.names = {int(i): int(n) for n, i in self.ids.items()}
        drv = BASE["DRIVE"]
        fork = drv["fork"]
        self.b = b = FunctionType(
            fork.__code__, dict(fork.__globals__, HALVES=2 * TURNS + 10)
        )(bank)
        b.priority = b.priority.copy()
        b.priority[self.ids[W]] = [self.ids[u] for u in (V, H, S)]
        b.a = replace(b.a, priority=b.priority)
        self.backend = drv["native"]().advance
        self.view = drv["View"](*(getattr(b, k).ctypes.data for k in drv["FIELDS"]))
        self.initial = b.credit + b.debit
        self.total = int(b.stock.sum())
        self.ledger = []
        self.stock0 = {
            u: int(b.stock[self.ids[u]]) for u in set(PILOT) | set(COAST) | {X}
        }
        self.hand0 = {u: int(b.hand[self.ids[u]]) for u in self.stock0}
        self.ticks = {u: 0 for u in MOTORS}
        self.pending = False
        self.retired = defaultdict(int)
        self.shots = []
        assert not b.mask.any()
        for home in MOTORS:
            self.buy(home, 3 * TURNS, "prepay")
        b.progress[1] = 0

    def buy(self, u, n, reason):
        i = self.ids[u]
        self.b.stock[i] += n
        self.total += n
        self.ledger.append(
            [u, int((self.b.credit[i] + self.b.debit[i]) - self.initial[i]), n, reason]
        )

    def remove(self, u):
        i = self.ids[u]
        assert self.b.stock[i] > 0
        self.b.stock[i] -= 1
        self.b.stock[self.b.a.sink] += 1

    def step(self, forward=False, winding=()):
        b = self.b
        before = b.credit + b.debit
        assert (
            self.backend(
                ctypes.byref(self.view), b.a.sink, b.a.bea, b.front.shape[1], 0, 1
            )
            == 0
        )
        outs = defaultdict(list)
        ins = defaultdict(list)
        for i in np.flatnonzero(before != b.credit + b.debit):
            u = self.names[int(i)]
            for raw in b.words(i)[before[i] :]:
                tag, op = divmod(int(raw), 8)
                if op < 3:
                    outs[u].append((self.names[b.near[i, op]], tag))
                else:
                    ins[u].append((self.names[b.priority[i, op - 3]], tag))
        done = set()
        for u in MOTORS:
            if not outs[u]:
                continue
            assert len(outs[u]) == 3
            self.ticks[u] += 1
            for v, tag in outs[u]:
                assert (u, tag) in ins[v]
                if u == R and v == NEXT and self.pending:
                    self.remove(R)
                    self.pending = False
                else:
                    self.remove(v)
                self.retired[u, v] += 1
        for u in winding:
            if outs[u]:
                ((v, _),) = outs[u]
                self.remove(v)
                done.add(u)
        if forward and any(u == V for u, t in ins[R]):
            assert not self.pending
            self.pending = True
        assert int(b.stock.sum()) == self.total and b.stock.min() >= 0
        return outs, ins, done

    def wind(self, source):
        b = self.b
        hands = self.hand0.copy()
        hands[J] = list(b.near[self.ids[J]]).index(
            self.ids[X if source == "mirror" else B]
        )
        targets = {u: h for u, h in hands.items() if u not in MOTORS}
        # All preparation issues are caught before further spending. Each step
        # rotates just one ordinary door per funded station, also at W or V.
        assert all(int(b.stock[self.ids[u]]) == self.stock0[u] for u in targets), [
            (u, self.stock0[u], int(b.stock[self.ids[u]]))
            for u in targets
            if int(b.stock[self.ids[u]]) != self.stock0[u]
        ]
        for _ in range(2):
            needs = {u for u, h in targets.items() if int(b.hand[self.ids[u]]) != h}
            for u in sorted(needs):
                assert b.stock[self.ids[u]] == 1
                self.buy(u, 1, "wind")
            while needs:
                _, _, done = self.step(winding=needs)
                needs -= done
        assert all(int(b.hand[self.ids[u]]) == h for u, h in targets.items())

    def shot(self, source, index, withheld=False):
        b = self.b
        mark = 1 if index == 0 else 4
        if index:
            self.wind(source)
        b.mask[self.ids[J]] |= mark
        if source == "mirror":
            b.mask[self.ids[X]] |= mark * 2
        # Issue fresh paint only after all winding has settled.
        self.buy(W, 1, "pilot")
        for _ in range(30):
            _, heard, _ = self.step()
            if any(u == K and t & mark for u, t in heard[V]):
                self.remove(V)
                break
        else:
            raise AssertionError("pilot did not return")
        wait = self.ticks[S] + 2
        while self.ticks[S] < wait:
            self.step()
        if withheld:
            self.shots.append([source, "withheld"])
            return
        self.buy(W, 3, "command")
        opened = reached = ack = False
        for _ in range(30):
            outs, heard, _ = self.step(forward=True)
            if not opened and any(u == W for u, t in heard[V]):
                b.stock[b.a.sink] -= 1
                b.stock[self.ids[V]] += 1
                assert b.stock[self.ids[V]] == 3
                for u in (H, S):
                    assert any(p == W for p, t in heard[u])
                    self.remove(u)
                opened = True
            if any(u == V for u, t in heard[W]):
                assert opened and not ack
                self.remove(W)
                ack = True
            if any(u == PRE and t & mark for u, t in heard[S]):
                self.remove(S)
                reached = True
            if reached and any(u == S and t & mark for u, t in heard[W]):
                assert opened and ack and not self.pending
                self.shots.append([source, "returned"])
                return
        raise AssertionError("coast did not land")

    def finish(self):
        b = self.b
        for _ in range(4):
            self.step()
        rows = {}
        charts = {}
        for i in np.flatnonzero(self.initial != b.credit + b.debit):
            u = self.names[int(i)]
            rows[u] = b.words(i)[self.initial[i] :].tobytes().hex()
            charts[u] = [
                [self.names.get(int(k)) for k in a[i]] for a in (b.near, b.priority)
            ]
        assert max(self.ticks.values()) < TURNS
        return dict(
            shots=self.shots,
            pages=rows,
            charts=charts,
            grants=self.ledger,
            ticks=self.ticks,
            retirement={f"{u}/{v}": n for (u, v), n in self.retired.items()},
        )


def run(width):
    results = {}
    for sense in (-1, 1):
        for code in ("DM", "DD", "D-", "MD", "MM"):
            sources = ["mirror" if x == "M" else "direct" for x in code]
            b = Bench(width, sense, sources[0])
            for i, source in enumerate(sources):
                b.shot(source, i, withheld=code[i] == "-")
            results[f"{sense}/{code}"] = b.finish()
    return results


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = run(8)
    assert data == run(9)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(data), "paired continuous programmes reproduce on both collars")
