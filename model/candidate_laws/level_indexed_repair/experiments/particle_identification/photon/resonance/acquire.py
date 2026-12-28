"""Drive a radial pickup from actual payments to 160 and report to 1601."""

import copy
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np
from scipy.linalg import eigh_tridiagonal

HERE = Path(__file__).resolve().parent
P = HERE.parents[1]
BENCH = runpy.run_path(str(HERE.parent / "angular_aperture/work/acquire.py"))
# The work benchmark loads the reference-law engine and its physical chart.
from engine import FIELDS, View, native  # noqa: E402

reserve, advance_reserved = BENCH["reserve"], BENCH["advance_reserved"]
Settlement, peers = BENCH["Settlement"], BENCH["peers"]

D, PILOT, DRIVE, W, MARKER = 160, 167, 417, 1601, 1606
CUTS = (0, 3, 6, 10, 13)


def radial_step():
    model = runpy.run_path(str(P / "energy/meter.py"))
    _, diag, hop = model["original_radial"]()
    vals, vecs = eigh_tridiagonal(
        diag, np.full(len(diag) - 1, hop), select="i", select_range=(0, 0)
    )
    state = vecs[:, 0]
    image = diag * state
    image[:-1] += hop * state[1:]
    image[1:] += hop * state[:-1]
    assert np.linalg.norm(image - vals[0] * state) < 1e-10
    return {n: np.exp(n * 1j * vals[0]) for n in (4, 5)}


def prepare(radius, source):
    mesh, loc, stock, hand = BENCH["base"](radius, 2, 1)
    for j, u in enumerate(BENCH["SHUTTERS"]):
        stock[loc(u)] = int(j % 3 == 2)
    stock[loc(D)] = int(source == "deposit")
    stock[loc(162)] = 0
    for u, v in ((D, PILOT), (PILOT, 162), (185, 162)):
        hand[loc(u)] = peers(u).index(v)
    if source == "flight":
        stock[loc(BENCH["SOURCE"])] += 1
    elif source == "replacement":
        stock[loc(DRIVE)] += 1
    bank = Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    assert bank.settled and not bank.mask.any()
    return bank, loc


def permit(bank, actions):
    actions = np.asarray(actions, dtype=np.int32)
    view = View(*(getattr(bank, key).ctypes.data for key in FIELDS))
    assert native().mounted(
        ctypes.byref(view), bank.a.sink, bank.a.bea, bank.front.shape[1],
        actions.ctypes.data, len(actions)
    ) == 0


def reading(bank, target, drive, step):
    amplitude, hits = 0j, 0
    for w in bank.words(target):
        assert 0 <= w < 6
        if w >= 3:
            amplitude *= step
            if bank.priority[target, w - 3] == drive:
                amplitude += 1
                hits += 1
    return amplitude, hits


def report(bank, loc, early):
    trial = copy.deepcopy(bank)
    advance_reserved(trial, {loc(D): 4, loc(MARKER): 4}, limit=0)
    order = (D, MARKER) if early else (MARKER, D)
    permit(trial, [loc(u) for u in order for _ in range(3)])
    assert trial.credit[loc(W)] == bank.credit[loc(W)] + 2
    entries = {}
    for k in np.flatnonzero(trial.credit + trial.debit != bank.credit + bank.debit):
        u = int(2 * bank.a.names[k // 2] + k % 2)
        start = int(bank.debit[k] + bank.credit[k])
        entries[str(u)] = trial.words(k)[start:].tobytes().hex()
    return entries


def take(radius, steps):
    rows, all_sites = {}, set()
    old = json.loads(gzip.decompress((HERE.parent / "angular_aperture/work/books.json.gz").read_bytes()))
    for source in ("flight", "replacement", "deposit", "blank"):
        start, loc = prepare(radius, source)
        capture = BENCH["words"](start)
        if source == "flight":
            assert capture == old["cases"]["flight/2/1/2/0"]["capture"]
        for gap in ([0, 6, 13] if source in ("flight", "replacement") else [0]):
            events = ([DRIVE if n in (gap, 2 * gap, 3 * gap) else PILOT
                       for n in range(1, 40)] if gap else [PILOT] * 13)
            # Keep the drive budget and clock budget identical between the two trains.
            funds = {loc(u): 3 * events.count(u) for u in set(events)}
            bank = reserve(start, {**funds, loc(D): 4, loc(MARKER): 4})
            advance_reserved(bank, funds, limit=0)
            reports = {}
            held = {}
            for n in range(len(events) + 1):
                if n:
                    permit(bank, [loc(events[n - 1])] * 3)
                if (gap and n != 39) or (not gap and n not in CUTS):
                    continue
                z, hits = reading(bank, loc(D), loc(DRIVE), steps[4])
                if gap:
                    values = {"power_low": abs(z)**2 > .5, "power_high": abs(z)**2 > 8,
                              "reset_low": hits > .5, "reset_high": hits > 8}
                else:
                    values = dict(zip(("Re+", "Im+", "Re-", "Im-"),
                                      [a > .5 for a in (z.real, z.imag, -z.real, -z.imag)]))
                # The receipt order, funding and time of a given comparator are fixed.
                # All comparator forks branch at this actual local cut.
                for channel, choice in values.items():
                    entries = report(bank, loc, choice)
                    reports[f"{n}/{channel}"] = entries
                    all_sites.update(entries)
                if source == "flight" and not gap:
                    other, _ = reading(bank, loc(D), loc(DRIVE), steps[5])
                    for channel, v in zip(("Re+", "Im+", "Re-", "Im-"),
                                          (other.real, other.imag, -other.real, -other.imag)):
                        choice = v > .5
                        entries = report(bank, loc, choice)
                        held[f"{n}/{channel}"] = entries
                        all_sites.update(entries)
            words = BENCH["words"](bank)
            all_sites.update(words)
            rows[f"{source}/{gap}"] = dict(capture=capture, science=words, reports=reports)
            if held:
                rows[f"{source}/{gap}"]["fiveDwells"] = held
    return dict(cases=rows, rosters={s: list(peers(int(s))) for s in all_sites})


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit("Run with assertions enabled. --record creates the archive.")
    step = radial_step()
    result = take(15, step)
    assert result == take(16, step)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if "--record" in sys.argv:
        if not path.exists():
            with path.open("xb") as target:
                target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Two collars matched all captures, local clock books and 116 terminal reports.")
