"""Acquire clocked first-return contacts on the previously surveyed source mounts."""

from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BENCH = run_path(str(HERE.parent / "work_ruler/acquire.py"))
STATIC = HERE.parents[1]
SOURCE = run_path(str(STATIC / "read.py"))
SERVICE = BENCH["STATIC_API"]["S"]
mount_meters = run_path(str(HERE / "meters.py"))["mount_meters"]
TURNS = 32
HORIZON = 24


def selected(paths, a, b):
    choices = []
    for j, path in enumerate(paths):
        if a in path[1:]:
            cut = path.index(a, 1)
            prefix = path[: cut + 1]
            if b in prefix and all(i < 6 for i in prefix):
                choices.append((cut, j, prefix))
    _, j, route = min(choices)
    return j, route


def trials(priority, intermediate):
    for launch in (2, 3) if intermediate else (1, 4):
        modes = ["now", "w1", "w2", "w4"]
        if priority == "native" and launch == 1:
            modes.extend(["w0", "blocked", "dark"])
        for mode in modes:
            yield launch, mode


def exposure(cold, meters, name, launch, mode):
    caller, remote = [clock.receiver for clock in meters.clocks]
    budget = Counter(meters.reserve_budget(TURNS))
    budget.update([caller, remote])
    bank = SERVICE.reserve(cold, budget)
    SERVICE.advance_reserved(bank, meters.funding(TURNS), limit=0)
    retire = Counter()
    admits = []
    launched = supported = False
    first_receipt = None

    def admit(u):
        admits.append([name(u), int(bank.credit[u]), int(bank.debit[u]), *ticks])
        SERVICE.advance_reserved(bank, [u], limit=0)

    while not bank.settled:
        for u, v, retired in meters.step(bank, accept_terminal=(caller, 2)):
            if retired:
                retire[name(u), name(v)] += 1
        ticks = meters.readings(bank)
        if bank.debit[caller] == 2:
            stop = "ack"
            break
        if ticks[0] >= HORIZON:
            stop = "horizon"
            break
        if mode != "dark" and not launched and ticks[0] == launch:
            admit(caller)
            launched = True
        if mode.startswith("w") and not supported and bank.credit[remote] > ticks[1]:
            if first_receipt is None:
                tick_word = meters.incoming_slot[meters.clocks[1].rim, remote]
                date = 0
                for word in bank.words(remote):
                    if word == tick_word:
                        date += 1
                    elif word >= 3:
                        first_receipt = date
                        break
                assert first_receipt is not None
            if ticks[1] >= first_receipt + int(mode[1:]):
                admit(remote)
                supported = True
    else:
        raise ValueError("Prepaid clock expired before endpoint or horizon")
    assert (stop == "horizon") == (mode in ("dark", "blocked")), (launch, mode, ticks)
    assert int(bank.stock[bank.a.sink]) == retire.total()
    occupied = np.flatnonzero(bank.debit + bank.credit)
    pages = {str(name(u)): bank.words(u).tobytes().hex() for u in occupied}
    assert sum(len(row) // 2 for row in pages.values()) == int(
        bank.credit.sum() + bank.debit.sum()
    )
    return dict(
        pages=pages,
        clocks=[[name(i) for i in c] for c in meters.clocks],
        admits=admits,
        retires=[[*edge, n] for edge, n in sorted(retire.items())],
        stop=stop,
    ), occupied


def openings(mount, paths, circuits):
    if circuits:
        for a in range(6):
            seen = set()
            for j, path in enumerate(paths[f"{mount}/{a}"]):
                if a not in path[1:]:
                    continue
                route = path[: path.index(a, 1) + 1]
                if max(route) < 6 and route not in seen:
                    yield a, route[1], j, route
                    seen.add(route)
    else:
        for a, b in [(0, i) for i in (1, 2, 3)] + [(i, 0) for i in (1, 2, 3)]:
            j, route = selected(paths[f"{mount}/{a}"], a, b)
            yield a, b, j, route


def acquire(level, width, intermediate=False, circuits=False):
    mesh, ids, ref = BENCH["mount"](level, width)
    sites = ref["sites"]
    loc = [ids[u] for u in sites]
    ring = loc[:6]
    paths, _, _ = SOURCE["read_records"](ref, SOURCE["MOUNTS"])
    panels = {}
    chart = {}

    def name(u):
        if u < 0 or u == mesh.sink:
            return -1
        return int(2 * int(mesh.names[u // 2]) + u % 2) if level == 202 else int(u)

    assert [name(u) for u in loc] == sites
    for mount, promoted in SOURCE["MOUNTS"].items():
        for a, b, j, route in openings(mount, paths, circuits):
            key = f"{mount}/{a}"
            hand = np.zeros_like(mesh.hand)
            hand[loc[:12]] = ref["initial"]
            for shot in ref["groups"][key][:j]:
                for slot, row in shot.items():
                    u = loc[int(slot)]
                    hand[u] = (hand[u] + sum(w < 3 for w in bytes.fromhex(row))) % 3
            stock = np.zeros_like(mesh.stock)
            stock[ring] = 1
            stock[[loc[6 + i] for i in promoted]] = 1
            runs = {}
            for gear in ("third",) if circuits else ("direct", "third"):
                native = mount_meters(mesh, ring, a, b, divided=gear == "third")
                for priority in (
                    ("native",) if circuits else ("native", "first", "last")
                ):
                    opening, meters = native.with_priorities(mesh, priority, priority)
                    stocks, hands = stock.copy(), hand.copy()
                    meters.prepare(stocks, hands)
                    cold = {}
                    for vacancy in (False, True):
                        start = stocks.copy()
                        if vacancy:
                            start[ring[b]] = 0
                        cold[vacancy] = SERVICE.Settlement(
                            replace(opening, stock=start, hand=hands)
                        ).advance()
                        assert cold[vacancy].settled and not len(cold[vacancy].tape)
                    schedule = (
                        [(2, "now")] if circuits else trials(priority, intermediate)
                    )
                    for launch, mode in schedule:
                        data, occupied = exposure(
                            cold[mode.startswith("w") or mode == "blocked"],
                            meters,
                            name,
                            launch,
                            mode,
                        )
                        for u in occupied:
                            chart[str(name(u))] = [
                                [name(v) for v in row]
                                for row in (mesh.near[u], mesh.priority[u])
                            ]
                        runs[f"{gear}/{priority}/{launch}/{mode}"] = data
            label = f"{key}/{b}/{j}" if circuits else f"{key}/{b}"
            panels[label] = dict(shot=j, route=list(route), runs=runs)
    return dict(sites=sites, chart=chart, panels=panels, turns=TURNS, horizon=HORIZON)


if __name__ == "__main__":
    args = sys.argv[1:]
    if not __debug__ or set(args) - {
        "--record",
        "--intermediate",
        "--circuits",
        "1",
        "202",
    }:
        raise SystemExit(
            "Enable assertions. Optional: --record, --intermediate or --circuits, 1 or 202."
        )
    intermediate = "--intermediate" in args
    circuits = "--circuits" in args
    if circuits and intermediate:
        raise SystemExit("Choose one campaign per run.")
    for level in (1, 202):
        if any(k in args for k in ("1", "202")) and str(level) not in args:
            continue
        result = acquire(level, 4, intermediate, circuits)
        if level == 202:
            assert result == acquire(level, 6, intermediate, circuits), (
                "Collars disagree"
            )
        raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        prefix = "circuits" if circuits else "phase" if intermediate else "books"
        path = HERE / f"{prefix}{level}.json.gz"
        if "--record" in args and not path.exists():
            with path.open("xb") as file:
                file.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(f"Level {level} matches {path.name}", flush=True)
