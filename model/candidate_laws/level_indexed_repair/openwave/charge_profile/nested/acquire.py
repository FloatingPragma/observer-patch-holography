"""Acquire exposure, funded local assays and addressed probe receipts under native service."""

import argparse
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from continuation import advance_reserved, reserve  # noqa: E402 — load the repository-local implementation.
from engine import FIELDS, Settlement, View, native  # noqa: E402 — load the repository-local implementation.
from opening import prepare  # noqa: E402 — load the repository-local implementation.


def records(bank, previous):
    changed = np.flatnonzero(bank.debit[:38] + bank.credit[:38] > previous[:38])
    return {
        str(u): bank.words(u)[int(previous[u]):].tobytes().hex() for u in changed
    }


def fund(parent, station, amount, *, release=False):
    grants = {station: amount}
    bank = reserve(parent, grants)
    advance_reserved(bank, grants, limit=-1 if release else 0)
    return bank


def mounted(bank, u):
    view = View(*(getattr(bank, key).ctypes.data for key in FIELDS))
    station = ctypes.c_int32(u)
    return native().mounted(
        ctypes.byref(view), bank.a.sink, bank.a.bea, bank.front.shape[1],
        ctypes.byref(station), 1,
    )


def measure(parent, geometry):
    previous = parent.debit + parent.credit
    assays = []
    for u in range(38):
        bank = fund(parent, u, 2)
        for _ in range(3):
            code = mounted(bank, u)
            if code == 8:
                break
            if code:
                raise RuntimeError(f"Assay at {u} failed with native code {code}")
        else:
            raise RuntimeError(f"Assay at {u} exceeded its funded window")
        assays.append(records(bank, previous))
    probes = {}
    for s, (w, _) in geometry.items():
        bank = fund(parent, w, 2)
        if mounted(bank, w) or mounted(bank, s):
            raise RuntimeError(f"Incomplete external probe through {w}, {s}")
        probes[str(s)] = records(bank, previous)
    return {"assays": assays, "probes": probes}


def apparatus(a, doors, c):
    """The four pre-exposure mountings and their settled cuts."""
    geometry = {}
    hand = a.hand.copy()
    stock = np.zeros_like(a.stock)
    for s in doors[c]:
        inward = doors[s].index(c)
        o, w = doors[s][(inward + 1) % 3], doors[s][(inward + 2) % 3]
        geometry[s] = (w, o)
        stock[s] = 1
        hand[s] = inward
        hand[w] = doors[w].index(s)
    assert len({v for pair in geometry.values() for v in pair}) == 6
    for preturned in (None, *doors[c]):
        mount = hand.copy()
        if preturned is not None:
            mount[preturned] = (mount[preturned] + 1) % 3
        blank = Settlement(replace(a, stock=stock, hand=mount, mask=a.mask * 0))
        blank.advance()
        assert not (blank.credit + blank.debit).any()
        yield preturned, blank, geometry


def exposure_grants(c, shell, preturned):
    launches = [("direct", c)]
    if preturned is None:
        launches += [("spectator", 23)] + [(f"via-{s}", s) for s in shell]
    return launches


def station_map(a):
    assert np.flatnonzero(a.active).tolist() == list(range(38))
    return [[38 if v == a.sink else int(v) for v in row] for row in a.near[:38]]


def run(reverse_priority):
    a = prepare(0, seed=1879, placement=1, stock=1, reverse_priority=reverse_priority)
    doors = station_map(a)
    series = {}
    for c in (8, 0, 16):
        configurations = {}
        for preturned, blank, geometry in apparatus(a, doors, c):
            exposures = {}
            for label, grant in exposure_grants(c, doors[c], preturned):
                bank = fund(blank, grant, 1, release=True)
                assert bank.settled
                exposures[label] = {
                    "exposure": records(bank, blank.credit + blank.debit),
                    "post": measure(bank, geometry),
                }
            configurations[str(preturned)] = {
                "before": measure(blank, geometry), "exposures": exposures
            }
        series[str(c)] = configurations
    return {"doors": doors, "priority": a.priority[:38].tolist(), "centres": series}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(
        {s: run(v) for s, v in (("ordinary", False), ("reversed", True))},
        sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    if gzip.decompress(path.read_bytes()) != raw:
        raise ValueError("Reacquired books differ from the archive")
    print("Reproduced two priorities, three centres and 48 funded exposures.")
