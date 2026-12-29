"""Transmit two positive aperture readings along a fixed commissioned path to Z."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if (p / "SPEC.md").is_file())
pay = run_path(
    str(
        LAW
        / "experiments/particle_identification/propagation/ordinary_front/work/acquire.py"
    )
)["pay"]
SUFFIXES = ("7", "0", "19788033", "59364096", "79152129", "39576064", "1", "6", "5")


def enrolled(homes):
    def exact(name):
        if len(name) < 2:
            return int(name)
        (chosen,) = (h for h in homes if str(h).endswith(name))
        return chosen

    return [exact(name) for name in SUFFIXES], exact("59364103")


def ask(bank, rig, record, decisions, reverse=False):
    from continuation import reserve, advance_reserved

    loc, homes = rig["loc"], rig["homes"]
    path, last = enrolled(homes)
    z = path[3]
    routes = (path[:4], list(reversed(path[3:])))
    grants = {loc(h): 7 for h in [*path, last]}
    installed = reserve(bank, grants)
    advance_reserved(installed, grants, limit=0)
    assert not installed.remaining and sum(grants.values()) == 70

    def op(h):
        return [
            int(x) % 8
            for x in installed.words(loc(h))[
                int(bank.credit[loc(h)] + bank.debit[loc(h)]) :
            ]
        ]

    def send(h, target, n):
        for _ in range(6):
            t = pay(installed, loc(h))
            assert t is not None
            if t[1] == str(target):
                n -= 1
                if n == 0:
                    return
        raise AssertionError("Failed to deliver the registered burst")

    def inlet(h, prev):
        return 3 + list(installed.a.priority[loc(h)]).index(loc(prev))

    for side in (1, 0) if reverse else (0, 1):
        route = routes[side]
        send(route[0], route[1], 1 + decisions[side])
        for i in range(1, len(route) - 1):
            h = route[i]
            assert all(w >= 3 for w in op(h))
            n = op(h).count(inlet(h, route[i - 1]))
            assert n in (1, 2)
            send(h, route[i + 1], n)
    assert all(inlet(z, route[-2]) in op(z) for route in routes)
    send(z, last, 1)
    assert inlet(last, z) in op(last)
    send(last, z, 1)
    assert op(z)[-1] == inlet(z, last)
    return record(bank, installed)
