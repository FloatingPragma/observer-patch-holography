"""Acquire native repeated passages, a global inventory, and the same-bond work."""

import argparse
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
EXPERIMENTS = HERE.parents[3]
sys.path.insert(0, str(EXPERIMENTS / "particle_identification/energy/recoil"))
import sphere
from engine import FIELDS, View, native

MOUNTS = [
    [
        32670726,
        32670723,
        32670725,
        32670721,
        [
            [33358340, 33358343, 33358336, 32670721],
            [
                32670748,
                32670739,
                32676876,
                32676889,
                32676866,
                32676871,
                32676864,
                32670721,
            ],
        ],
    ],
    [
        32674326,
        32674321,
        32674323,
        32674325,
        [
            [32674416, 32674423, 32674418, 32674325],
            [
                33360908,
                33360921,
                33360898,
                32674309,
                32674332,
                32674335,
                32674330,
                32674325,
            ],
        ],
    ],
]
LEADS = {
    32670726: [
        [
            32670758,
            32670757,
            32670780,
            32670771,
            32670774,
            32670769,
            32670816,
            32670729,
            32670734,
            32670733,
            32670744,
            32670723,
        ],
        [
            32676884,
            32676891,
            32676874,
            32676879,
            32676872,
            32670737,
            32670742,
            32670741,
            32670746,
            32670751,
            32670744,
            32670723,
        ],
        [
            32676894,
            32676891,
            32676874,
            32676879,
            32676872,
            32670737,
            32670742,
            32670741,
            32670746,
            32670751,
            32670744,
            32670723,
        ],
    ],
    32674326: [
        [
            32674328,
            32674307,
            32674310,
            32674305,
            33360896,
            33360903,
            33360900,
            33360925,
            33360926,
            33360923,
            33360906,
            33360911,
            33360904,
            32674321,
        ],
        [
            32674394,
            32674399,
            32674392,
            32674371,
            33360932,
            33360957,
            33360958,
            33360955,
            33360948,
            33360995,
            33360998,
            33360993,
            33360904,
            32674321,
        ],
        [
            32670726,
            32670721,
            32676864,
            32674305,
            33360896,
            33360903,
            33360900,
            33360925,
            33360926,
            33360923,
            33360906,
            33360911,
            33360904,
            32674321,
        ],
    ],
}
PARK = [sphere.chart(33360944)[0], 33360944, 33360946]


def opening(mount, reporters, width, priority, broken, roster, leads=()):
    v, a, b, u, tails = mount
    aim = {z: v for z in (a, b, u)} | {v: a}
    for start, lead in zip((a, b), tails):
        assert sphere.chart(start)[(sphere.chart(start).index(v) + 1) % 3] == lead[0]
        aim.update(zip(lead, lead[1:]))
    for lead in leads:
        for z, out in zip(lead, lead[1:]):
            assert aim.setdefault(z, out) == out
    assert not set(PARK) & aim.keys()
    sites = set(aim) | set(reporters) | set(PARK)
    for _ in range(width):
        sites.update(n for z in tuple(sites) for n in sphere.chart(z))
    mesh = sphere.native_map(sites)
    ids = {
        2 * h + lane: 2 * i + lane for i, h in enumerate(mesh.names) for lane in (0, 1)
    }
    stock = np.zeros_like(mesh.stock)
    hand = mesh.hand.copy()
    for z in (*reporters, *aim):
        stock[ids[z]] = 1
    holes = set(PARK)
    if broken:
        holes.update(lead[-2] for lead in tails)
    for z in holes:
        stock[ids[z]] = 0
    for z, dest in aim.items():
        hand[ids[z]] = sphere.chart(z).index(dest)
    order = mesh.priority.copy()
    if priority == 0:
        order = np.sort(mesh.near, axis=1)
        order[order == mesh.sink] = -1
    mesh = replace(mesh, stock=stock, hand=hand, priority=order)
    # Direct receivers of every enrolled testing permission also need a complete roster.
    witness = set(reporters) | set(aim)
    witness |= {x for z in witness for x in sphere.chart(z) if not sphere.drain(x // 2)}
    for z in witness:
        slots = [2 * mesh.names[k // 2] + int(k % 2) for k in order[ids[z]] if k >= 0]
        layout = [list(sphere.chart(z)), slots]
        assert set(slots) == {x for x in layout[0] if not sphere.drain(x // 2)}
        assert roster.setdefault(str(z), layout) == layout
    return sphere.Settlement(mesh).advance(), ids


def counts(bank):
    return bank.credit + bank.debit


def delta(bank, old):
    return {
        str(2 * bank.a.names[j // 2] + int(j % 2)): bank.words(j)[int(old[j]) :]
        .tobytes()
        .hex()
        for j in np.flatnonzero(counts(bank) != old)
    }


def mounted(bank, sites):
    script = np.array(sites, dtype=np.int32)
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
    return native().mounted(
        ctypes.byref(view),
        bank.a.sink,
        bank.a.bea,
        bank.front.shape[1],
        script.ctypes.data,
        len(script),
    )


def inventory(bank, ids, reporters):
    unit = [ids[z] for z in reporters]
    sample = sphere.reserve(bank, unit * 2)
    old = counts(sample)
    sphere.advance_reserved(sample, unit * 2, limit=0)
    assert mounted(sample, unit) == 0
    return delta(sample, old)


def challenge(bank, ids, v):
    i = ids[v]
    sample = sphere.reserve(bank, [i])
    out = []
    for funded in (False, False, True):
        if funded:
            sphere.advance_reserved(sample, [i], limit=0)
        old = counts(sample)
        err = mounted(sample, [i])
        out.append(dict(funded=funded, status=int(err), books=delta(sample, old)))
    old = counts(bank)
    one = sphere.reserve(bank, [])
    while one.debit[i] == bank.debit[i]:
        sphere.advance_reserved(one, limit=1)
    assert delta(one, old) == out[0]["books"]
    return out


def compare(ready, ids, mount, reporters, src, park, broken):
    v, a, b, u, tails = mount
    bank = sphere.reserve(ready, [ids[z] for z in (park, src, u) if z is not None])
    if park is not None:
        sphere.advance_reserved(bank, [ids[park]])
    assert not counts(bank).any()
    first = counts(bank)
    sphere.advance_reserved(bank, [ids[src]], limit=0)
    cut = []
    if broken:
        sphere.advance_reserved(bank)
        assert bank.settled and bank.credit[ids[u]] == 0
        cut.append(delta(bank, first))
        first = counts(bank)
        sphere.advance_reserved(bank, [ids[u]], limit=0)
    k = sphere.chart(u).index(v)
    while not bank.sent[ids[u], k]:
        assert not bank.settled
        sphere.advance_reserved(bank, limit=1)
    cut.append(delta(bank, first))
    return dict(
        src=src,
        park=park,
        legs=cut,
        work=challenge(bank, ids, v),
        inventory=inventory(bank, ids, reporters),
    )


def run(width):
    original = json.load(
        gzip.open(
            EXPERIMENTS / "collective_current/signed_source/two_turns/inventory.json.gz"
        )
    )
    reporters = original["reporters"]
    rosters = [{}, {}]
    settings = []
    for p, roster in enumerate(rosters):
        for mount in MOUNTS:
            v, a, b, u, _ = mount
            for broken in (False, True):
                ready, ids = opening(mount, reporters, width, p, broken, roster)
                rows = [
                    compare(ready, ids, mount, reporters, src, park, broken)
                    for src in ((a, b) if broken else (u, a, b))
                    for park in PARK
                ]
                settings.append(
                    dict(
                        priority=p,
                        mount=mount,
                        broken=broken,
                        blank=inventory(ready, ids, reporters),
                        rows=rows,
                    )
                )
                leads = LEADS[v]
                ready, ids = opening(mount, reporters, width, p, broken, roster, leads)
                launched = [
                    compare(ready, ids, mount, reporters, seq[0], None, broken)
                    for seq in leads
                ]
                settings.append(
                    dict(
                        priority=p,
                        mount=mount,
                        broken=broken,
                        leads=leads,
                        blank=inventory(ready, ids, reporters),
                        rows=launched,
                    )
                )
    return dict(
        settings=settings,
        rosters=rosters,
        reporters=reporters,
        support=original["support"],
        park=PARK,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    a = run(5)
    assert a == run(9)
    raw = json.dumps(a, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if args.record:
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Both collars reproduce the regional, global and paid-work records.")
