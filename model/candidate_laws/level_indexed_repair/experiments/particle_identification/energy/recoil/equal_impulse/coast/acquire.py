"""Send the intact target and a separately funded pulse through two timing gates."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
GEO = run_path(str(HERE / "geometry.py"))
whole, fixture = GEO["whole"], GEO["fixture"]


def shoot(port, line, case, schedule, length, slow, flip, ready_finisher=False):
    guide, used, setting = fixture(2000)
    stations = guide["ports"]
    trap, h, dead, f = (line[k] for k in ("trap", "gate", "dump", "finish"))
    entry = line.get("entry", trap)
    lead = line.get("lead", (trap, h))
    signal = line["slow" if slow else "signal"]
    pilot = line["pilots"][length]
    if case == "steered":
        for site, nxt in (
            (stations[port]["ring"], stations[port]["gate"]),
            (stations[port]["gate"], trap),
        ):
            setting[site] = whole.chart(site).index(nxt)
    for path in (signal, pilot, lead):
        for site, nxt in zip(path, path[1:]):
            setting[site] = whole.chart(site).index(nxt)
    setting[h] = whole.chart(h).index(pilot[1] if schedule == "early" else signal[1])
    setting[entry] = whole.chart(entry).index(dead if schedule == "early" else h)
    (side,) = set(whole.chart(f)) - {signal[-2], pilot[-2]}
    assert side not in set(signal) | set(pilot) | used and not whole.drain(side // 2)
    setting[f] = whole.chart(f).index(side)
    area = {side} | used | set(lead) | set(signal) | set(pilot) | {dead}
    mesh = whole.native_map(area)
    ids = {s: 2 * mesh.names.index(s // 2) + s % 2 for s in area}
    physical = {i: s for s, i in ids.items()}
    hand, stock, priority = mesh.hand.copy(), mesh.stock.copy(), mesh.priority.copy()
    for s, k in setting.items():
        hand[ids[s]] = k
    empty = {p["trap"] for p in stations.values()} - {trap}
    empty |= {dead, side}
    if not ready_finisher:
        empty.add(f)
    for s in empty:
        stock[ids[s]] = 0
    if flip:
        row = priority[ids[f]]
        row[:] = [*reversed([x for x in row if x >= 0]), *[x for x in row if x < 0]]
    origin = trap if case == "local" else stations[0]["donors"][0]
    inputs = [origin] + ([stations[port]["donors"][0]] if case == "hit" else [])
    budget = inputs + (
        [h, h] if schedule == "early" else [h] if schedule == "late" else []
    )
    cold = whole.Settlement(
        replace(mesh, stock=stock, hand=hand, priority=priority)
    ).advance()
    bank = whole.reserve(cold, [ids[s] for s in budget])
    stamps = []

    def give(sites):
        for site in sorted(set(sites)):
            i = ids[site]
            stamps.append(
                [site, int(bank.debit[i] + bank.credit[i]), sites.count(site)]
            )
        whole.advance_reserved(bank, [ids[s] for s in sites], limit=0)

    def until(test):
        for _ in range(80):
            if test():
                return
            assert not bank.settled
            bank.advance(limit=1)
        raise AssertionError("No enrolled detector event")

    if schedule == "early":
        give([h, h])
        until(lambda: bank.credit[ids[dead]] == 1)
    give(inputs)
    if schedule == "late":
        until(lambda: bank.sent[ids[h], whole.chart(h).index(signal[1])] == 1)
        give([h])
    until(lambda: bank.credit[ids[f]] == (1 if schedule == "off" else 2))
    assert (
        bank.debit[ids[f]] <= int(ready_finisher)
        and not bank.credit[mesh.sink]
        and not bank.stock[mesh.sink]
    )
    pages = {
        physical[int(i)]: bank.words(i).tobytes().hex()
        for i in np.flatnonzero(bank.debit + bank.credit)
    }
    return dict(
        pages=pages, grants=stamps, empty=sorted(empty), origin=origin, side=side
    )


def acquire(ready_finisher=False):
    lines = {port: GEO["rail"](port) for port in (0, 2, 4)}
    near, priority, trials = {}, {}, {}
    for port, line in lines.items():
        cases = ("solo", "local") if not port else ("hit", "steered", "local")
        for case in cases:
            settings = [("off", min(line["pilots"]), False, False)]
            for length in line["pilots"]:
                settings.extend(
                    (when, length, slow, flip)
                    for when in ("early", "late")
                    for slow in (False, True)
                    for flip in (False, True)
                )
            for when, length, slow, flip in settings:
                name = f"{port}/{case}/{when}/{length}/{int(slow)}/{int(flip)}"
                trial = shoot(
                    port, line, case, when, length, slow, flip, ready_finisher
                )
                for s in trial["pages"]:
                    near[s] = whole.chart(s)
                    priority[s] = whole.priorities(s)
                trials[name] = trial
    return dict(lines=lines, near=near, priority=priority, trials=trials)


if __name__ == "__main__":
    args = set(sys.argv[1:])
    if not __debug__ or args - {"--record", "--ready"}:
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    ready = "--ready" in args
    data = json.dumps(acquire(ready), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("ready.json.gz" if ready else "books.json.gz")
    if "--record" in args and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
