"""Offer actual three-door jobs at the wave detector and intercept its third payment."""

from copy import deepcopy
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parent / "acquire.py"))
B = L["BASE"]
PAY = B["PAY"]
RIG = L["RIG"]
U = 62737
OLD = json.loads(gzip.decompress((HERE.parent / "wider.json.gz").read_bytes()))


def budget(b):
    return [int(b.stock[: b.a.sink].sum()), int(b.stock[b.a.sink])]


def turn(b, i, gain):
    cp = deepcopy(b)
    cp.stock[i] += gain
    tickets = []
    ref = []
    for k in range(3):
        t = PAY(cp, i)
        if not t:
            ref.append(k)
            cp.stock[i] += 1
            t = PAY(cp, i)
        assert t is not None
        tickets.append(t)
    extra = []
    while t := PAY(cp, i):
        extra.append(t)
    return dict(tickets=tickets, refused=ref, extra=extra)


def drain(b, i, hold, restore):
    cp = deepcopy(b)
    if hold:
        cp.stock[i] -= 1
        cp.stock[cp.a.sink] += 1
        if restore:
            cp.stock[cp.a.sink] -= 1
            cp.stock[i] += 1
    result = []
    while t := PAY(cp, i):
        result.append(t)
    return result


def exposure(rev, delay, arm):
    bank, coords, _ = L["WIDE"](44, rev)
    names, _, contacts = RIG["layout"](202, L["PATHS"])
    ix = {h: i for i, h in enumerate(bank.a.names)}

    def idx(u):
        return 2 * ix[u // 2] + u % 2

    def name(i):
        return str(2 * bank.a.names[i // 2] + i % 2) if i != bank.a.sink else None

    u = idx(U)

    def receiver_book(i):
        return [
            [name(int(k)) for k in field[i]] for field in (bank.near, bank.priority)
        ]

    clock = idx(names[contacts(RIG["STATIONS"][2])[2]])
    clockword = 3 + list(bank.priority[u]).index(clock)
    src = idx(names[L["CENTRE"]])
    sm = idx(names[contacts(L["CENTRE"])[1]])
    armed = 3 + list(bank.priority[src]).index(sm)
    if delay:
        while armed not in bank.words(src):
            bank.advance(limit=1, reverse=rev)
    early = []
    for k in L["ARMS"][arm]:
        path = L["PATHS"][k]
        for x, y in zip(path, path[1:]):
            t = PAY(bank, coords[x])
            assert t and t[:2] == [str(names[x]), str(names[y])]
            early.append(t)
    old = OLD[f"202/44/{int(rev)}/{delay}"][arm]
    assert early == old["early"]
    ticks = sum(int(w) % 8 == clockword for w in bank.words(u))
    gates = {}
    post = {}
    suffix = []
    for w in reversed(bank.words(u)):
        if int(w) % 8 < 3:
            break
        suffix.append(int(w) % 8)
    pending = clockword in suffix
    captured = None
    directional = {}
    outflows = {}
    fixed = int(bank.near[u, 2])
    roster = {u, fixed, *map(int, bank.near[u]), *map(int, bank.near[fixed])}
    assert bank.a.sink not in roster
    supplement = dict(
        station=name(fixed),
        initial={name(i): int(bank.a.stock[i]) for i in roster},
        charts={name(i): receiver_book(i) for i in roster},
        post={},
        at={},
    )
    while ticks < 10:
        begin = int(bank.credit[u] + bank.debit[u])
        bank.advance(limit=1, reverse=rev)
        word = bytes(bank.words(u)[begin:])
        if word and pending:
            assert all(v % 8 < 3 for v in word)
            post[str(ticks)] = begin + len(word)
            if ticks in (6 + delay, 7 + delay):
                supplement["post"][str(ticks)] = dict(
                    prefix={name(i): bank.words(i).tobytes().hex() for i in roster},
                    jobs=drain(bank, fixed, False, False),
                )
            if len(word) == 3 and 5 <= ticks <= 9:
                assert captured is None
                j = int(bank.near[u, word[-1] % 8])
                assert j == fixed
                # Its three inlets may also have received guide deposits. Keep all of them.
                ordinary = drain(bank, j, False, False)
                held = drain(bank, j, True, False)
                rescue = drain(bank, j, True, True)
                assert rescue == ordinary and held == ordinary[:-1]
                # A matched continuation reuses the entire cut's holdings, marks,
                # hands and lane. The external purse stays inaccessible thereafter.
                initial = budget(bank)
                phase = int(bank.progress[0]) % 2
                branches = {}
                for mode, h in (("pass", 0), ("hold", 1)):
                    stock = bank.stock.copy()
                    stock[j] -= h
                    stock[bank.a.sink] += h
                    tail = type(bank)(
                        replace(
                            bank.a,
                            stock=stock,
                            hand=bank.hand.copy(),
                            mask=bank.mask.copy(),
                        )
                    )
                    tail.progress[0] = phase
                    tail.advance(reverse=rev)
                    leakers = []
                    for site, side in zip(
                        *np.where((tail.near == tail.a.sink) & (tail.sent > 0)),
                        strict=True,
                    ):
                        physical = int(name(int(site)))
                        home = RIG["LAB"]["discs"]["near"](physical // 2)[int(side)]
                        dest = 2 * home + 1 - physical % 2
                        inside = home in ix
                        assert not inside or home % 257 == 139
                        leakers.append(
                            [
                                str(physical),
                                int(side),
                                str(dest),
                                bool(inside),
                                int(tail.sent[site, side]),
                            ]
                        )
                    outflows[mode] = leakers
                    branches[mode] = dict(
                        budget=budget(tail),
                        to_collectors=int(tail.sent[tail.near == tail.a.sink].sum()),
                        detector=tail.words(u).tobytes().hex(),
                        payee=tail.words(j).tobytes().hex(),
                    )
                captured = dict(
                    tick=ticks,
                    payee=name(j),
                    ordinal=[int(bank.debit[u]), int(bank.credit[j])],
                    prefix={name(i): bank.words(i).tobytes().hex() for i in [u, j]},
                    initial_local=int(bank.a.stock[j]),
                    initial=initial,
                    chart=receiver_book(j),
                    pass_jobs=ordinary,
                    held_jobs=held,
                    restored_jobs=rescue,
                    branches=branches,
                )
            pending = False
        if clockword in word:
            assert all(v % 8 >= 3 for v in word)
            ticks += 1
            pending = True
            if ticks in (6 + delay, 7 + delay):
                modes = {}
                for mode, subtract, restore in (
                    ("pass", 0, 0),
                    ("hold", 1, 0),
                    ("restore", 1, 1),
                ):
                    probe = deepcopy(bank)
                    probe.stock[u] -= subtract
                    probe.stock[probe.a.sink] += subtract
                    if restore:
                        probe.stock[u] += 1
                        probe.stock[probe.a.sink] -= 1
                    probe.advance(limit=1, reverse=rev)
                    modes[mode] = dict(
                        prefix={
                            name(i): probe.words(i).tobytes().hex() for i in roster
                        },
                        jobs=drain(probe, fixed, False, False),
                    )
                assert modes["pass"] == modes["restore"]
                directional[str(ticks)] = modes
            if 5 <= ticks <= 9:
                supplement["at"][str(ticks)] = {
                    name(i): bank.words(i).tobytes().hex() for i in roster
                }
                gates[str(ticks)] = dict(
                    length=begin + len(word),
                    turn=turn(bank, u, 0),
                    gain=turn(bank, u, 1),
                )
    bank.advance(reverse=rev)
    assert int(bank.sent.sum()) == old["total"]
    assert all(
        bank.words(idx(int(k))).tobytes().hex() == v for k, v in old["books"].items()
    )
    return (
        outflows,
        directional,
        supplement,
        dict(
            initial_local=int(bank.a.stock[u]),
            chart=receiver_book(u),
            clock=name(clock),
            gates=gates,
            post=post,
            third=captured,
            final=budget(bank),
        ),
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    result = {}
    extra = {}
    direction = {}
    terminal = {}
    for rev in (False, True):
        for delay in (0, 1):
            for arm in L["ARMS"]:
                key = f"{int(rev)}/{delay}/{arm}"
                terminal[key], direction[key], extra[key], result[key] = exposure(
                    rev, delay, arm
                )
            print("window", 47 + 4 * rev, "delay", delay, "completed", flush=True)
    for filename, data in (
        ("assays.json.gz", result),
        ("payee.json.gz", extra),
        ("shutter.json.gz", direction),
        ("terminal.json.gz", terminal),
    ):
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / filename
        if sys.argv[1:] and not path.exists():
            path.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
