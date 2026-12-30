"""Pay a reciprocal turn before a free optical crossing, then probe at named receipts."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FIELD = run_path(str(HERE.parent / "acquire.py"))
FLIGHT = run_path(str(HERE.parents[1] / "flight_field_energy/acquire.py"))
S, BENCH, PEERS = (FIELD[k] for k in ("LAB", "BENCH", "PEERS"))
reserve, admit = FIELD["reserve"], FIELD["admit"]
attempt = FLIGHT["LOSS"]["attempt"]
LABS = ((2004, 2027, 2007, 2000), (1988, 1827, 1991, 1986))
BUDGET = 42


def cut_pages(bank, start):
    pages = {}
    for i in np.flatnonzero(start != bank.debit + bank.credit):
        label = 2 * int(bank.a.names[i // 2]) + i % 2
        pages[str(label)] = bank.words(int(i))[int(start[i]):].tobytes().hex()
    return pages


def face(u, v):
    path = [u, v]
    while True:
        doors = PEERS(path[-1])
        w = doors[(doors.index(path[-2]) + 1) % 3]
        if w == u:
            break
        assert w not in path and len(path) < 12
        path.append(w)
    i = path.index(min(path))
    return tuple(path[i:] + path[:i])


def price(bank, loc, u):
    i = loc(u)
    probe = reserve(bank, {i: 2})
    before = probe.debit + probe.credit
    for cost in range(3):
        if attempt(probe, i):
            return [cost, cut_pages(probe, before)]
        assert not cut_pages(probe, before) and cost < 2
        admit(probe, {i: 1}, limit=0)
    raise AssertionError(u)


def snapshot(bank, loc, faces):
    return {str(u): price(bank, loc, u) for u in sorted({v for f in faces for v in f})}


def retire(bank, i):
    assert bank.stock[i] >= 1
    bank.stock[i] -= 1
    bank.stock[bank.a.sink] += 1


def run(width, sense, stations, turned, live):
    g, s, w, m = stations
    faces = sorted({face(u, v) for u in (g, s) for v in PEERS(u)})
    mesh, loc, stock, hands = BENCH["base"](width, 2, sense)
    for j, u in enumerate(BENCH["SHUTTERS"]):
        stock[loc(u)] = int(j % 3 == 2)
    stock[loc(160)] = stock[loc(162)] = 0
    for u, v in ((160, 167), (167, 162), (185, 162), (g, s), (s, g)):
        hands[loc(u)] = PEERS(u).index(v)
    assert PEERS(g)[(hands[loc(g)] + 1) % 3] == w
    cold = S["Settlement"](replace(mesh, stock=stock, hand=hands)).advance()
    assert not (cold.credit + cold.debit).any()
    prep = reserve(cold, [loc(g), loc(s)])  # An unspent reserve leaves room for the mounted pair.
    admit(prep, [loc(g)], limit=0)
    ref = prep.debit + prep.credit
    if turned:
        assert attempt(prep, loc(g)) and attempt(prep, loc(s))
    assert prep.stock[loc(g)] == 2 and prep.stock[loc(s)] == 1
    retire(prep, loc(g))
    prep.advance()
    commissioning = cut_pages(prep, ref)
    assert not prep.mask.any() and np.array_equal(prep.stock[:-1], cold.stock[:-1])
    calibration = snapshot(prep, loc, faces)
    assert cold.stock[loc(m)] in (0, 1)
    dose = BUDGET + 1 - int(prep.stock[loc(m)])
    bank = reserve(prep, {loc(m): dose, loc(1940): 1})
    admit(bank, {loc(m): dose}, limit=0)
    clock, steps, cuts = 0, [], {}
    for _ in range(40):
        before = bank.debit + bank.credit
        bank.advance(limit=1)
        pages = cut_pages(bank, before)
        if not pages:
            continue
        retired, science = [], []
        for label, raw in pages.items():
            u = int(label)
            for word in bytes.fromhex(raw):
                if word < 3:
                    v = PEERS(u)[word]
                    if u == m:
                        retire(bank, loc(v))
                        retired.append(v)
                        clock += int(v == w)
                    else:
                        science.append((u, v))
        assert len(science) <= 1
        trigger = ""
        if science:
            u, v = science[0]
            if v == g and "incident" not in cuts:
                trigger = "incident"
            elif u == g and "outgoing" not in cuts:
                trigger = "outgoing"
            if trigger:
                cuts[trigger] = snapshot(bank, loc, faces)
        launch = live and clock == 1 and all(not entry[2] for entry in steps)
        if launch:
            admit(bank, [loc(1940)], limit=0)
        steps.append([pages, sorted(retired), launch, trigger])
        if clock == 13:
            break
    assert clock == 13 and set(cuts) == ({"incident", "outgoing"} if live else set())
    return {"faces": faces, "commission": commissioning, "cold_jobs": calibration,
            "fund_motor": dose, "steps": steps, "jobs": cuts}


def campaign(width):
    return {f"{g}/{sense}/{turned}/{live}": run(width, sense, (g, s, w, m), turned, live)
            for g, s, w, m in LABS for sense in (-1, 1)
            for turned in (0, 1) for live in (0, 1)}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = campaign(15)
    assert data == campaign(16)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both physical collars match on all 16 acquisitions.")
