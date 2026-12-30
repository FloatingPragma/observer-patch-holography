"""Mount a fixed feeder and a second paid route into the original receiver."""

from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
PAGES = run_path(str(HERE.parent / "originals/acquire.py"))
LAB = PAGES["ASSAY"]
BOARD = LAB["BOARD"]
R = LAB["R"]
X, FORK, FUEL, STOP = LAB["X"], 32673433, 32673450, 32670737
SETTINGS = BOARD["SETTINGS"]


def trace(u, doors):
    path = [u]
    for door in doors:
        path.append(BOARD["peers"](path[-1])[int(door)])
    return path


POWER = trace(FUEL, "222122112")
ARM = trace(FORK, "00112211001021200010001021000011011000102100001101100010210000122112")
DECOY, DELAY = 32673460, 32673470
PLATES = (32677844, 32677036)


@cache
def layout(width, sense, separate):
    mesh, ids, src, gates, _, _ = BOARD["board"](width, sense)
    original = set(BOARD["flight"](1)) | set(BOARD["flight"](-1))
    original.update(u for tree in [src, *gates] for branch in tree for u in branch)
    assert POWER[-1] == ARM[0] == FORK and ARM[-1] == X
    assert set(POWER) & set(ARM) == {FORK, ARM[1]}
    assert (set(POWER) | set(ARM)) & original == {FORK, gates[0][-1][0], X}
    used = original | set(POWER) | set(ARM) | {STOP}
    used.update(map(int, LAB["reference_books"]()["1/1"]["meter_start"]))
    stock, hand, mask = mesh.stock.copy(), mesh.hand.copy(), mesh.mask.copy()

    def aim(u, v):
        index = ids[u]
        assert index < mesh.sink and not mask[index]
        stock[index] = 1
        hand[index] = BOARD["peers"](u).index(v)

    aim(DECOY, 32673467)
    aim(DELAY, 32673467)
    aim(32673467, FUEL)
    mask[ids[DECOY]] = 1
    for u, v in zip(POWER, POWER[1:]):
        aim(u, v)
    if separate:
        aim(ARM[1], ARM[2])
    # On a common release the fork and last feeder take their next ordinary door.
    for u, v in zip(ARM[2:], ARM[3:]):
        aim(u, v)
    stock[ids[STOP]] = 0
    controls = []
    for site, palette in zip(PLATES, BOARD["PALETTES"], strict=True):
        tree = BOARD["tree"](site, used, ids)
        assert tree
        controls.append(tree)
        stock[ids[site]] = 0
        for branch, ink in zip(tree, palette, strict=True):
            for u, v in zip(branch, branch[1:]):
                aim(u, v)
                used.add(u)
            mask[ids[branch[0]]] = ink
    return replace(mesh, stock=stock, hand=hand, mask=mask), controls


def prepare(width, sense, source, separate=False):
    mounted, controls = layout(width, sense, separate)
    parent, ids, names, _, gates, _, _ = LAB["prepare_source"](
        width, sense, source, lambda mesh, ids: mounted
    )
    old = LAB["reference_books"]()[f"{sense}/{source}"]
    assert gates == old["gates"]
    return parent, ids, names, gates, controls, DECOY if separate else FUEL


def shot(opening, p, q, power=True, launch=LAB["service"]):
    parent, ids, names, gates, controls, donor = opening
    bank = LAB["NATIVE"]["fork"](parent)
    stages = []

    def pay(grants, drive=LAB["service"]):
        before = bank.credit + bank.debit
        drive(bank, ids, grants)
        assert not bank.stock[bank.a.sink]
        stages.append(LAB["delta"](bank, before, names))

    grants = LAB["select"](gates, p, 0)
    for tree, palette, mark in zip(controls, BOARD["PALETTES"], LAB["colours"](q), strict=True):
        grants.append(tree[palette.index(mark)][0])
    pay(grants + ([donor] if power else []), launch)
    if power:
        for funds in ([R["A"]], [R["PILOT"]], [R["M"]], [R["K"]], [R["B"], R["M"]]):
            pay(funds)
    signed = PAGES["survey"](bank, ids, names, (X, PAGES["JOB"]))
    return dict(stages=stages, signed=signed)


def campaign(width, sense, source):
    opening = prepare(width, sense, source)
    parent, ids, names, _, trees, _ = opening
    archived = LAB["BOARD"]["LEVELS"]["load"](HERE.parent / "pages.json.gz")[f"{sense}/{source}"]
    assert LAB["delta"](parent, np.zeros_like(parent.credit), names) == archived["head"]
    marks = {str(names[i]): int(parent.a.mask[i]) for i in np.flatnonzero(parent.a.mask)}
    rows = {f"{p}/{q}": shot(opening, p, q) for p in SETTINGS for q in SETTINGS}
    dark = {str(p): shot(opening, p, 15 ^ p, False) for p in SETTINGS}
    separate = {}
    if source == 2:
        other = prepare(width, sense, source, True)
        assert other[4] == trees and LAB["delta"](
            other[0], np.zeros_like(parent.credit), names
        ) == archived["head"]
        assert np.array_equal(other[0].a.mask, parent.a.mask)
        separate = {str(p): shot(other, p, 15 ^ p) for p in SETTINGS}
    return dict(rows=rows, dark=dark, separate=separate, trees=trees, marks=marks)


def narrow(wide):
    """The six-wide board lacks 32673033, which precedes 32673035 at 32673038."""
    from copy import deepcopy

    six = deepcopy(wide)
    for trial in [*six["rows"].values(), *six["separate"].values()]:
        books = trial["stages"][0]
        receipt, issue = bytes.fromhex(books["32673038"])
        assert receipt % 8 == 4 and issue % 8 == 1
        books["32673038"] = bytes([receipt - 1, issue]).hex()
    return six


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. Omit --record to verify.")
    records = {}
    for sense in (-1, 1):
        for source in BOARD["SOURCES"]:
            row = campaign(7, sense, source)
            assert row == campaign(8, sense, source)
            assert narrow(row) == campaign(6, sense, source)
            records[f"{sense}/{source}"] = row
            print("Widths 6, 7 and 8", sense, source, flush=True)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
