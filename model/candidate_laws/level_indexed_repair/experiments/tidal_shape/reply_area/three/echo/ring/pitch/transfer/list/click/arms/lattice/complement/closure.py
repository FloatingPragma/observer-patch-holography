"""Closure of the measured periods under a pulse, including all grant orders."""

from functools import cache
from itertools import combinations
from pathlib import Path
from runpy import run_path

B = run_path(str(Path(__file__).with_name("plan.py")))
E, C, P, IDS = (B[k] for k in ("E", "C", "P", "IDS"))
quiet = E["quiet"]
turn = E["turn"]


def account(s):
    # The second coordinate includes a fixed change of origin for the starting doors.
    def component(h, m):
        chips = sum(h[i + 1] * s[i + 6] for i in range(6))
        entries = sum(
            h[i + 1] - (h[IDS.index(u) + 1] if u in IDS else 0)
            for i in range(6)
            for u in P["NEAR"][i + 1][: s[i]]
        )
        return (chips + entries) % m

    return component(C["a"], 8), (component(C["h"], 10) + 2) % 10


@cache
def choices(keys):
    return [
        (g, tuple(i for i in keys if i not in g))
        for size in range(len(keys) + 1)
        for g in combinations(keys, size)
    ]


def prove(*, recovered=None):
    E["drift"]()
    for h, m in ((C["a"], 8), (C["h"], 10)):
        assert (h[1] + h[4]) % m == 0
        for i, doors in enumerate(P["NEAR"][1:7], 1):
            assert (
                3 * h[i] - sum(h[IDS.index(v) + 1] for v in doors if v in IDS)
            ) % m == 0
    assert 5 * 21 / 40 + 4 - 9 < -1
    assert 16 * 3 / 4 - 2 * 4 - 4 >= 0
    assert C["label"]((0, 0), IDS) == (0, 0)
    read = {}
    pending = []

    def register(s):
        assert quiet(s, 4) == s
        k = account(s)
        assert read.setdefault(k, E["periods"](s)) == E["periods"](s)

    for k, plan in B["openings"]().items():
        s = P["FIRST"][1:7] + tuple(plan.count(u) for u in IDS)
        assert account(s) == k
        y = quiet(s, 24)
        register(y)
        assert account(y) == k
        pending.append((y, IDS))
    assert len(read) == 80
    # Finish one pulse and allow the next. Any omitted workers can be
    # dropped from the current pulse; they add no payments while pending.
    seen = set(pending)
    stable = set()
    checked = set()
    longest = 0
    while pending:
        s, rem = pending.pop()
        assert max(s[6:]) <= 4
        if recovered is not None:
            y = quiet(s, 7)
            # A smaller remaining set means at least one worker actually received a grant.
            recovered[y] = recovered.get(y, False) or rem != IDS
        if s not in checked:
            checked.add(s)
            y = quiet(s, 7)
            assert account(y) == account(s)
            if y not in stable:
                register(y)
                stable.add(y)
                edge = (y, IDS)
                if edge not in seen:
                    seen.add(edge)
                    pending.append(edge)
            if quiet(quiet(s, 6), 4) != quiet(s, 6):
                longest += 1
        for grant, r in choices(rem):
            t = turn(s, grant)[0]
            if (t, r) not in seen:
                seen.add((t, r))
                pending.append((t, r))
    print(
        "Pending sets and services",
        len(seen),
        "quiet positions",
        len(stable),
        "need seven",
        longest,
    )
    assert longest > 0
    # This check includes the local balance and the aggregate sign independently.
    assert all(
        C["label"](k, (u,) + tuple(v for v in IDS if v != u)) == k
        for u in IDS
        for k in read
    )
    return read


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    prove()
