"""Measure the reciprocal work matrix using serial, fully journalled native grants."""

import ctypes
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
old = run_path(str(HERE.parent / "program.py"))
P = run_path(str(HERE.parents[2] / "acquire.py"))["P"]
from engine import FIELDS, View, native  # noqa: E402 (native path from the historical fixture)

labels = "CWMJKLRT"
site = {letter: old[letter] for letter in labels}
src = {"W": "W", "T": "T", "LR": "LR", "TT": "TT"}
components = {
    name: "".join(k * bag.get(site[k], 0) for k in labels)
    for name, bag in ((key, old[key]) for key in "BUD")
}
held = {
    word: "".join(components[k] for k in word)
    for word in ("B", "U", "D", "BB", "BBB", "UD", "UUD", "UDD")
}


class Mount:
    def __init__(self, wide, mode, prior, *, attachment=("R", 33360993), second=None, bridge=None):
        occupied, hand, _ = old["r"]["past"]["start"](mode, prior[mode]["launch"])
        self.sites = dict(site)
        if wide:
            anchor, neighbour = attachment
            assert set(P.chart(neighbour)) & set(site.values()) == {site[anchor]}
            self.sites["A"] = neighbour
            if second is not None:
                other, extra = second
                assert other != anchor
                assert set(P.chart(extra)) & set(self.sites.values()) == {site[other]}
                self.sites["E"] = extra
        if bridge is not None:
            assert wide and second is not None
            assert set(P.chart(bridge)) & set(self.sites.values()) == {
                self.sites["A"], self.sites["E"]
            }
            self.sites["H"] = bridge
        self.workers = list(self.sites.values())
        catch = sorted(
            {v for u in self.workers for v in P.chart(u)} - set(self.workers)
        )
        assert set(site.values()) <= occupied and all(P.chart(v) for v in catch)
        mesh = P.native_map(set(catch + self.workers))
        ids = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
        self.working = [ids[u] for u in self.workers]
        self.pockets = [ids[u] for u in catch]
        self.all = {u: ids[u] for u in self.workers + catch}
        self.local = {v: u for u, v in ids.items()}
        self.reverse = mode == "opposite"
        priority = mesh.priority.copy() if self.reverse else np.sort(mesh.near, axis=1)
        priority[priority == mesh.sink] = -1
        stock = np.zeros_like(mesh.stock)
        stock[self.working] = 1
        self.mesh = replace(
            mesh, stock=stock, priority=priority, mask=np.zeros_like(mesh.mask)
        )
        self.start = [
            int(hand.get(u, 0)) if u in site.values() else 0 for u in self.workers
        ]
        self.roster = {
            u: [self.local.get(int(v)) for v in priority[i]]
            for u, i in self.all.items()
        }

    def trial(self, doors, recipe, *, commission=False, max_cycles=20000):
        mesh = self.mesh
        hand = np.zeros_like(mesh.hand)
        hand[self.working] = doors
        bank = P.Settlement(replace(mesh, hand=hand)).advance()
        capacity = np.zeros(mesh.sink + 1, dtype=np.int64)
        capacity[list(self.all.values())] = 2**20
        bank.start = np.r_[np.int64(0), capacity.cumsum()]
        bank.tape = np.zeros(int(bank.start[-1]), dtype=np.uint8)
        view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
        run = native().advance
        sources = [self.all[self.sites[k]] for k in recipe]
        pockets = self.pockets
        for cycle in range(1, max_cycles + 1):
            for i in sources:
                bank.stock[i] += 1
                bank.progress[1] = 0
                err = run(
                    ctypes.byref(view), mesh.sink, mesh.bea, bank.front.shape[1], 0, -1
                )
                assert err == 0 and bank.settled and bank.stock[pockets].sum() == 1
                bank.stock[pockets] = 0
            final = bank.hand[self.working].tolist()
            if commission or doors == final:
                break
        else:
            raise RuntimeError(f"No return within {max_cycles} repetitions")
        assert np.array_equal(bank.stock, mesh.stock)
        counts = {
            k: Fraction(int(bank.sent[self.all[u], 0]), cycle)
            for k, u in self.sites.items()
        }
        books = {u: bank.words(i).tobytes().hex() for u, i in self.all.items()}
        return dict(repetitions=cycle, recipe=recipe, books=books), final, counts


def measure(mount, frozen=None):
    doors = dict(zip(mount.workers, mount.start, strict=True))
    setup, ready, _ = mount.trial(mount.start, "".join(mount.sites), commission=True)
    shots, counts = {}, {}

    def shoot(name, recipe):
        shots[name], _, counts[name] = mount.trial(ready, recipe)

    for name, recipe in src.items():
        shoot(name, recipe)

    def side(row):
        return row["L"] + row["R"] - 2 * row["T"]

    xy = side(counts["W"]) - side(counts["T"])
    yy = side(counts["LR"]) - side(counts["TT"])
    balance = xy / yy if frozen is None else frozen
    a, b = balance.numerator, balance.denominator
    assert a > 0 and b >= 2 * a
    shoot("plus", "W" * b)
    shoot("minus", "T" * (b - 2 * a) + "L" * a + "R" * a)
    for name, recipe in held.items():
        shoot(name, recipe)
    return dict(
        sites=mount.sites, doors=doors, priority=mount.roster, setup=setup, shots=shots
    ), balance


def acquire():
    prior = old["r"]["load"](HERE.parents[1] / "books.json.gz")
    result = {}
    frozen = None
    for label, wide, mode in (
        ("eight", False, "pulse"),
        ("local", False, "local"),
        ("opposite", False, "opposite"),
        ("nine", True, "pulse"),
    ):
        mount = Mount(wide, mode, prior)
        if label == "local":
            # Identical local preparation after the archived local substitution.
            first = result["eight"]
            assert (
                mount.start == list(first["doors"].values())
                and mount.roster == first["priority"]
            )
            result[label] = {"samePreparation": "eight"}
            continue
        result[label], setting = measure(mount, frozen)
        if frozen is None:
            frozen = setting
        print(label, setting, flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Run with assertions, optionally --record to create the archive"
        )
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
