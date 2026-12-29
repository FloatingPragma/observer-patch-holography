"""Buy real local jobs along one unmodified flight and on physically stopped controls."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
N = run_path(str(HERE.parent / "search.py"))
CONT, BASE = N["CONT"], N["BASE"]


def acquire():
    bank, path, names = N["specimen"]()
    archived = N["NATIVE"]["load"](N["NATIVE"]["ENSEMBLE"])["1480"]["lastWalk"]
    spec = path[1:]
    src = spec[0]

    def next_ticket(state, u):
        old = int(state.debit[u])
        while int(state.debit[u]) == old:
            state.advance(limit=1)
        w = int(state.words(u)[-1])
        v = int(state.near[u, w % 8])
        return [
            names[u],
            names[v],
            w,
            int(state.words(v)[-1]),
            int(state.debit[u]),
            int(state.credit[v]),
        ]

    opening = next_ticket(bank, path[0])
    assert opening == archived[330] and int(bank.credit[src]) == 803
    first = CONT["reserve"](bank, [])
    sites = spec[:-1]
    touched = set(sites)
    touched.update(int(v) for u in sites for v in bank.near[u])
    assert bank.a.sink not in touched
    chart = {
        names[u]: [
            [names.get(int(v)) for v in bank.near[u]],
            [names.get(int(v)) for v in bank.priority[u]],
        ]
        for u in touched
    }

    def panel(state, turns=1, reverse=False):
        grants = [u for u in sites for _ in range(turns + 1)]
        probe = CONT["reserve"](state, grants)
        CONT["admit"](probe, grants, limit=0)
        data = {}
        for u in reversed(sites) if reverse else sites:
            pay = [BASE["pay"](probe, u) for _ in range(turns)]
            assert all(t and t[1] is not None for t in pay)
            data[names[u]] = pay
        return data

    standards = panel(first, 3)
    natural = [panel(bank)]
    route = []
    for i, u in enumerate(sites):
        ticket = next_ticket(bank, u)
        assert ticket == archived[331 + i]
        route.append(ticket)
        natural.append(panel(bank))
    stopped = []
    for n in range(1, len(spec)):
        gate = spec[n]
        status = {}
        for live in (False, True):
            fork = CONT["reserve"](first, [src])
            assert fork.stock[gate] == 1
            fork.stock[gate] -= 1
            fork.stock[fork.a.sink] += 1
            if not live:
                fork.stock[src] -= 1
                fork.stock[fork.a.sink] += 1
            credit = int(fork.credit[gate])
            journal_before = int(fork.debit.sum())
            fork.advance()
            assert fork.settled
            assert int(fork.credit[gate]) - credit == int(live)
            assert int(fork.debit.sum()) - journal_before == (n if live else 0)
            incoming = None
            if live:
                u = spec[n - 1]
                v = gate
                # The final payment ends at the parked gate. Both end entries are the last local words.
                incoming = [
                    names[u],
                    names[v],
                    int(fork.words(u)[-1]),
                    int(fork.words(v)[-1]),
                    int(fork.debit[u]),
                    int(fork.credit[v]),
                ]
                assert incoming == route[n - 1]
            status["live" if live else "off"] = {
                "intake": incoming,
                "jobs": panel(fork, reverse=bool(n % 2)),
            }
            if n == 9 and live:
                # Two separate donors outside the flight advance two observer clocks.
                observers = (spec[0], spec[-2])
                pilots = (1459, 3428)
                cash = [p for p in pilots for _ in range(6)]
                later = CONT["reserve"](fork, cash)
                CONT["admit"](later, cash, limit=0)
                prev = [(int(later.credit[u]), int(later.debit[u])) for u in observers]
                tickets = []
                for p in pilots:
                    for _ in range(6):
                        t = BASE["pay"](later, p)
                        assert t and t[1] is not None
                        tickets.append(t)
                    for q in [p, *later.near[p]]:
                        chart[names[int(q)]] = [
                            [names.get(int(v)) for v in later.near[q]],
                            [names.get(int(v)) for v in later.priority[q]],
                        ]
                after = [(int(later.credit[u]), int(later.debit[u])) for u in observers]
                assert all(
                    c1 == c0 + 2 and d1 == d0
                    for (c0, d0), (c1, d1) in zip(prev, after, strict=True)
                )
                held = {
                    "observers": [names[u] for u in observers],
                    "before": prev,
                    "after": after,
                    "tickets": tickets,
                    "jobs": panel(later),
                }
        stopped.append(status)
    return {
        "held": held,
        "chart": chart,
        "stations": [names[u] for u in spec],
        "opening": opening,
        "route": route,
        "standards": standards,
        "natural": natural,
        "stopped": stopped,
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / "books.json.gz"
    if sys.argv[1:] and not dst.exists():
        with dst.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dst.read_bytes()) == raw
    print("Natural flight, 18 stopped flights and 18 dark shutters reproduced.")
