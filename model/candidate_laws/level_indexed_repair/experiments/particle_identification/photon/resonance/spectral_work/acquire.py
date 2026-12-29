"""Pay work into a dated receiving station using a native three-door frequency divider."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
D, S, W, C, P = 160, 417, 1601, 1606, 320
nn, reserve, admit, permit = (
    LAB[x] for x in ("peers", "reserve", "advance_reserved", "permit")
)
words = LAB["BENCH"]["words"]
DRIVES = {
    "single": (),
    "six": (6, 12, 18, 24, 30, 36),
    "thirteen": (13, 26, 39, 52, 65, 78),
    "irregular": (1, 17, 18, 19, 35, 36),
}
GATES = (0, 18, 36, 39, 78)
OBS = tuple(sorted({D, S, W, C, P, *nn(D), *nn(S), *nn(W), *nn(C), *nn(P)}))


def local(bank, loc, roster):
    return {u: bank.words(loc(u)).tobytes().hex() for u in roster}


def offer(bank, station):
    action = ctypes.c_int32(station)
    view = LAB["View"](*(getattr(bank, k).ctypes.data for k in LAB["FIELDS"]))
    status = LAB["native"]().mounted(
        ctypes.byref(view),
        bank.a.sink,
        bank.a.bea,
        bank.front.shape[1],
        ctypes.addressof(action),
        1,
    )
    assert status in (0, 8)
    return status == 0


def price(bank, loc, refill=0):
    # Only W is permitted to work on this disposable copy.
    child = reserve(bank, {loc(W): refill})
    if refill:
        admit(child, [loc(W)] * refill, limit=0)
    roster = (W, *nn(W))
    old = local(child, loc, roster)
    while offer(child, loc(W)):
        pass
    return {u: s[len(old[u]) :] for u, s in local(child, loc, roster).items()}


def trial(radius, origin, program):
    base, loc = LAB["prepare"](radius, origin)
    initial = words(base)
    h = base.a.hand.copy()
    h[loc(D)] = nn(D).index(W)
    # D was an empty catch or a resident local deposit. No original issue is altered.
    bank = LAB["Settlement"](replace(base.a, hand=h)).advance()
    assert bank.settled and initial == words(bank) and not bank.mask.any()
    old = local(bank, loc, OBS)
    drive = DRIVES[program]
    # All programmes reserve and admit the identical clock and later-drive budget.
    # Permission is offered at S only at the enrolled times.
    bank = reserve(bank, {loc(D): 1, loc(P): 3 * 78, loc(C): 3 * 78, loc(S): 3 * 6})
    admit(bank, {loc(D): 1, loc(P): 3 * 78, loc(C): 3 * 78, loc(S): 3 * 6}, limit=0)
    panel = {}
    for slot in range(79):
        if slot:
            permit(bank, [loc(P)] * 3)
            permit(bank, [loc(C)] * 3)
        if slot in drive:
            permit(bank, [loc(S)] * 3)
        if slot in GATES:
            before = price(bank, loc)
        offer(bank, loc(D))
        if slot in GATES:
            panel[slot] = {
                "before": before,
                "after": price(bank, loc),
                "dates": [int(bank.credit[loc(W)]), int(bank.debit[loc(W)])],
            }
            if not slot:
                panel[slot]["plusTwo"] = price(bank, loc, 2)
    return {
        "capture": initial,
        "start": old,
        "final": local(bank, loc, OBS),
        "work": panel,
    }


def take(radius):
    cases = {}
    for origin, menu in (
        ("flight", DRIVES),
        ("replacement", ("single", "six", "thirteen")),
        ("deposit", ("single", "six")),
        ("blank", ("single", "six")),
    ):
        for programme in menu:
            cases[f"{origin}/{programme}"] = trial(radius, origin, programme)
    return {"rosters": {u: nn(u) for u in OBS}, "cases": cases}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    result = take(15)
    assert result == take(16)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(dest.read_bytes())
    print(
        "Both physical collars reproduced the eleven preparations and paid work panels."
    )
