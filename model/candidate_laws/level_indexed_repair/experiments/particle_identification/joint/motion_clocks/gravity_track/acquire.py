"""Freeze the bounded 1503/11 grant-36 path and price its registered encounters."""

from array import array
from dataclasses import replace
import ctypes
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[3]
FREE = EXP / "transverse_survey/reciprocal_beams/boundary_range/free_return"
LAB = runpy.run_path(str(FREE / "acquire.py"))
READ = runpy.run_path(str(FREE / "read.py"))
from engine import FIELDS, View, native  # noqa: E402

NAMES = (0, 7, 13, 26, 47)
EVENTS = {
    0: (1932, 1933, 1934),
    7: (1928,),
    13: (1974, 1975, 1976),
    26: (1966, 1967, 1968),
    47: (1908, 1909),
}
SUB = {(0, 1933), (47, 1908), (13, 1974), (13, 1975), (13, 1976)}


def attempt(bank, site):
    action = (ctypes.c_int32 * 1)(site)
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
    status = native().mounted(
        ctypes.byref(view),
        bank.a.sink,
        bank.a.bea,
        bank.front.shape[1],
        ctypes.addressof(action),
        1,
    )
    assert status in (0, 8)
    return status == 0


def fund(parent, site):
    cp = LAB["reserve"](parent, [site])
    LAB["advance_reserved"](cp, [site], limit=0)
    return cp


def panel(bank, sites):
    rows = {}
    for u in sorted(set(sites)):
        cp = LAB["reserve"](bank, [u])
        start = LAB["checkpoint"](cp)
        credit = int(cp.credit[u])
        entry = int(start[u])
        tries = []

        def take(grant):
            old = LAB["checkpoint"](cp)
            result = attempt(cp, u)
            tries.append([grant, result, LAB["since"](cp, old)])
            return result

        while take(0):
            assert len(tries) <= 1
        LAB["advance_reserved"](cp, [u], limit=0)
        assert take(1)
        rows[str(u)] = dict(credit=credit, entry=entry, attempts=tries)
    return rows


def run():
    seed, mask = 1503, 11
    old = READ["load"](FREE / "held-books.json.gz")[f"{seed}/{mask}"]["flights"]
    reader = READ["Reader"](READ["site_books"](seed, mask))
    cold = LAB["Settlement"](
        replace(LAB["prepare"](202, seed=seed, stock=4, reverse_priority=True), bea=47)
    ).advance()
    source = LAB["settle"](cold, LAB["grants"](mask, LAB["PAIRS"], "location"))
    assert (
        LAB["since"](source, LAB["checkpoint"](cold))
        == LAB["source_archive"](seed)["modes"]["location"]["runs"][str(mask)]["words"]
    )
    bank = LAB["reserve"](source, {47: 35})
    for frame in old[:35]:
        before = LAB["checkpoint"](bank)
        LAB["advance_reserved"](bank, [47])
        reader.read(frame, 47)
        assert LAB["since"](bank, before) == frame and bank.settled
    reference = panel(bank, NAMES)
    substitute = panel(fund(bank, 13), NAMES)
    start = LAB["checkpoint"](bank)
    path, legs = reader.read(old[35], 47)
    bank = fund(bank, 47)
    events = []
    pos = 0
    for step, (ticket, issue, receive) in enumerate(legs, 1):
        if not receive:
            continue
        v, _, credit = receive
        if credit not in EVENTS.get(v, ()):
            continue
        LAB["pay"](bank, array("i", path[pos : step - 1]))
        u = issue[0]
        assert bank.credit[v] == credit - 1 and bank.credit[u] == issue[2]
        shadow = None
        if (v, credit) in SUB:
            before = panel(bank, (u, v))
            direct = panel(fund(bank, v), (u, v))
            shadow = dict(prior=before, direct=direct)
        LAB["pay"](bank, array("i", [u]))
        assert bank.credit[v] == credit
        events.append(
            dict(
                step=step,
                ticket=ticket,
                issue=issue,
                receive=receive,
                panel=panel(bank, (*NAMES, u)),
                shadow=shadow,
            )
        )
        pos = step
    assert len(events) == sum(map(len, EVENTS.values()))
    LAB["pay"](bank, array("i", path[pos:-1]))
    bank.advance()
    assert bank.settled and LAB["since"](bank, start) == old[35]
    return dict(
        seed=seed,
        placement=mask,
        grant=36,
        quiet=reference,
        direct13=substitute,
        events=events,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    data = run()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Grant 36 and all earlier words reproduce. Twelve dated cuts, five last-link substitutions, and two settled-opening standards."
    )
