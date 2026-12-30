"""Fresh native cuts on five archived flights at the common station's first receipt."""

from collections import defaultdict, deque
from contextlib import contextmanager
from dataclasses import replace
from functools import cache
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
MOTION = HERE.parents[4] / "source_cone_geometry/free_release/source_motion"


LAW = HERE.parents[5]


@contextmanager
def preparation_imports():
    # The two archived experiments import different files as plain "acquire"
    # and "geometry". Give each preparation its original import search space.
    saved_path = sys.path[:]

    def local_module(module):
        filename = getattr(module, "__file__", None)
        return (
            filename
            and Path(filename).is_relative_to(LAW)
            and Path(filename).parent != LAW
        )

    old = {
        name: module
        for name, module in sys.modules.copy().items()
        if local_module(module)
    }
    for name in old:
        del sys.modules[name]
    sys.path[:] = [
        str(LAW),
        *(s for s in saved_path if not Path(s).is_relative_to(LAW)),
    ]
    try:
        yield
    finally:
        for name, module in sys.modules.copy().items():
            if local_module(module):
                del sys.modules[name]
        sys.modules.update(old)
        sys.path[:] = saved_path


@cache
def source_code():
    return run_path(str(MOTION / "acquire.py"))


@cache
def optical_code():
    return run_path(str(HERE.parent / "capture.py"))


@cache
def gravity_books():
    with gzip.open(MOTION / "books.json.gz", "rt") as records:
        return json.load(records)


@cache
def station_ids():
    panel = gravity_books()["14"]
    flights = panel["arms"]["blank"]["shots"]
    (launcher,) = (int(s) for s in flights if s.endswith("788033"))
    shot = flights[str(launcher)]
    path = run_path(str(MOTION / "read.py"))["flight"](
        launcher, shot["words"], panel["roster"], shot["loss"]
    )
    sites = tuple(path[2:6])
    assert tuple(s % 1000000 for s in sites) == (576065, 152128, 364097, 788032)
    (motor,) = (
        s for s in panel["roster"][str(sites[0])]["doors"] if s % 1000000 == 576070
    )
    return sites, motor, launcher


def book_delta(before, after, ids):
    changed = np.flatnonzero(after.credit + after.debit != before)
    names = {i: s for s, i in ids.items()}
    return {
        str(names[int(i)]): after.words(i)[int(before[i]) :].tobytes().hex()
        for i in changed
    }


def gravity(arm, width):
    if arm not in ("C3", "blank", "direct") or width not in (14, 18):
        raise ValueError("Gravity uses C3, blank or direct and widths 14 or 18.")
    g = source_code()
    S, OLD = g["S"], g["OLD"]
    from engine import Settlement
    from continuation import advance_reserved, reserve

    rig = OLD["LAB"]["RIG"]["prepare"](width)
    mesh, loc = rig["mesh"], rig["loc"]
    ids = {
        2 * h + lane: 2 * i + lane for i, h in enumerate(mesh.names) for lane in (0, 1)
    }
    home, b, c = rig["homes"]
    base, _ = rig["source_bank"]([home])
    hand = base.hand.copy()
    for u, delta in ((b, 1), (c, 1), (30, 2)):
        hand[loc(u)] = (int(hand[loc(u)]) + delta) % 3
    base = Settlement(
        replace(base.a, stock=base.stock.copy(), hand=hand, mask=base.mask.copy())
    ).advance()
    label = "C3" if arm == "C3" else "blank"
    donor = S["ORIGINAL"]["rows"][label]["donor"]
    funds = [loc(donor)] * (3 if arm == "C3" else 0)
    quiet = reserve(base, funds)
    quiet.mask[loc(donor)] = 1
    for u in (b, c):
        quiet.mask[loc(u)] = 2
    for u in S["ORIGINAL"]["guards"]:
        quiet.mask[loc(u)] |= 4
    advance_reserved(quiet, funds)
    if arm == "direct":
        quiet = reserve(quiet, [loc(c)])
        advance_reserved(quiet, [loc(c)])
    panel = gravity_books()[str(width)]
    booked = panel["arms"][arm]
    assert (
        quiet.settled
        and book_delta(base.credit + base.debit, quiet, ids) == booked["formation"]
    )
    sites, _, launch = station_ids()
    shot = booked["shots"][str(launch)]
    path = g["R"]["flight"](launch, shot["words"], panel["roster"], shot["loss"])
    queues = {int(s): deque(bytes.fromhex(h)) for s, h in shot["words"].items()}
    pairs = bytearray()
    for u, v in zip(path, path[1:]):
        if v is None:
            break
        out, inc = queues[u].popleft(), queues[v].popleft()
        assert (out >> 3) == (inc >> 3)
        assert panel["roster"][str(u)]["doors"][out & 7] == v
        assert panel["roster"][str(v)]["incoming"][(inc & 7) - 3] == u
        pairs.extend((out, inc))
    position = path.index(sites[0])
    assert path[position : position + 4] == list(sites)
    return (
        quiet,
        ids,
        launch,
        path[: position + 1],
        bytes(pairs[: 2 * position]),
        tuple(path),
    )


def optical(arm, width):
    if arm not in (-1, 1, "-1", "1", "cw", "ccw") or width not in (3, 4):
        raise ValueError("Optical uses the two signed senses and widths 3 or 4.")
    sense = {"cw": 1, "ccw": -1}.get(arm, arm)
    sense = int(sense)
    o = optical_code()
    opt, lab = o["OPT"], o["LAB"]
    mesh, ids, starts = opt["DRIVE"]["mount"](width, sense, "flight", "V-first")
    (launch,) = starts
    assert launch == 1940
    # Use the actual optical-X rest-work mounting, including its quiet meter.
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    hand[ids[o["A"]]] = lab["peers"](o["A"]).index(o["X"])
    for branch in o["PATHS"]:
        for u, v in zip(branch, branch[1:]):
            hand[ids[u]] = lab["peers"](u).index(v)
    for u in (*o["LEFT"][1:3], *o["RIGHT"][1:3], o["K"], o["PILOT"]):
        stock[ids[u]] = 1
    for u in (*o["SPARE"], o["B"], o["M"], o["W"]):
        stock[ids[u]] = 0
    quiet = lab["SP"]["Settlement"](replace(mesh, stock=stock, hand=hand)).advance()
    assert quiet.settled and not lab["book"](quiet)
    sites, motor, _ = station_ids()
    archived = bytes.fromhex(
        opt["OPTICAL"]["trials"][f"{sense}/flight"]["prefixes"]["at_D"]
    )
    path = [launch]
    pairs = []
    for out, inc in zip(archived[::2], archived[1::2], strict=True):
        u = path[-1]
        v = lab["peers"](u)[out & 7]
        assert mesh.near[ids[u], out & 7] == ids[v]
        assert mesh.priority[ids[v], (inc & 7) - 3] == ids[u] and out >> 3 == inc >> 3
        pairs.extend((out, inc))
        path.append(v)
        if v == sites[0]:
            break
    assert path[-2:] == [motor, sites[0]]
    cursor = len(pairs)
    first_three = [path[-1]]
    for out in archived[cursor : cursor + 6 : 2]:
        first_three.append(lab["peers"](first_three[-1])[out & 7])
    assert tuple(first_three) == sites
    return quiet, ids, launch, path, bytes(pairs), None


def opening(family, arm, width):
    """Return the live cut, physical maps, and exact archive-matched bilateral prefix.

    The native bank includes all historical formation tickets. 'prefix' and 'bytes'
    report only the scientific launch from its actual station through A's first
    scientific receipt. 'bytes' is hex, in alternating issue/receipt order.
    """
    if family not in ("optical", "gravity"):
        raise ValueError("Use optical or gravity.")
    with preparation_imports():
        quiet, ids, launch, path, expected, original_path = (
            gravity(arm, width) if family == "gravity" else optical(arm, width)
        )
        from continuation import advance_reserved, reserve
    sites, motor, _ = station_ids()
    a = ids[sites[0]]
    begin = quiet.credit + quiet.debit
    bank = reserve(quiet, [ids[launch]])
    advance_reserved(bank, [ids[launch]], limit=0)
    while bank.credit[a] == quiet.credit[a]:
        assert not bank.settled
        bank.advance(limit=1)
    assert bank.credit[a] == quiet.credit[a] + 1 and bank.debit[a] == quiet.debit[a]
    assert np.flatnonzero(bank.stock[: bank.a.sink] > 1).tolist() == [a]
    assert bank.a.near[a, int(bank.hand[a])] == ids[sites[1]]
    parts = defaultdict(bytearray)
    for u, v, out, inc in zip(
        path[:-1], path[1:], expected[::2], expected[1::2], strict=True
    ):
        parts[u].append(out)
        parts[v].append(inc)
    prefix = book_delta(begin, bank, ids)
    assert prefix == {str(u): bytes(words).hex() for u, words in parts.items()}
    return dict(
        bank=bank,
        ids=ids,
        sites=sites,
        motor=motor,
        launch=launch,
        prefix=prefix,
        path=path,
        bytes=expected.hex(),
        original_path=original_path,
    )
