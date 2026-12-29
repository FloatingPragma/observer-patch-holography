"""Reconstruct receipts that distinguish the parked X histories on named clocks.

The origin comparison uses only the registered preparations and paid observers.
An X credit is an arrival. A direct added grant changes X's budget without
adding a credit. Read the issue clock separately when comparing equal credits.
"""

from collections import deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPEN = run_path(str(HERE / "opened_x_read.py"))
RELEASE = run_path(str(HERE / "catch_release_read.py"))
load, peers, X, N, D, B, Z, P, T = (
    OPEN[k] for k in ("load", "peers", "X", "N", "D", "B", "Z", "P", "T")
)
L, R = OPEN["NX"]
FORK = 32676874
K = 32674318
CENTRE = HERE.parents[4] / "openwave/charge/coverage/central/optical_product"
RELAY = run_path(str(CENTRE / "relay_read.py"))
ARM = RELAY["ARM"]


def local_counts(raw):
    w = bytes.fromhex(raw)
    assert all(0 <= b < 6 for b in w)
    return [sum(b >= 3 for b in w), sum(b < 3 for b in w)]


def bilateral(path):
    words = {}
    for u, v in zip(path, path[1:]):
        words.setdefault(u, bytearray()).append(peers(u).index(v))
        words.setdefault(v, bytearray()).append(OPEN["SLOT"](u, v))
    return {u: x.hex() for u, x in words.items()}


def relay(trial, panel):
    result = [RELAY["trace"](r, panel, arm) for r, arm in zip(trial, ARM, strict=True)]
    return tuple(result)


def paid_walk(suffix, start):
    if not suffix:
        return []
    queues = {int(u): deque(bytes.fromhex(s)) for u, s in suffix.items()}
    working = OPEN["J"]["COLD"]["BASE"]["BASE"]["BASE"]["working"]
    path = [start]
    while queues.get(path[-1]):
        u = path[-1]
        door = queues[u].popleft()
        assert door < 3
        v = peers(u)[door]
        path.append(v)
        if not working(v):
            assert not queues.get(v)
            break
        assert queues[v].popleft() == OPEN["SLOT"](u, v)
    assert not any(queues.values())
    return path


def verify(data):
    assert set(data) == {"rows"}
    rows = data["rows"]
    cases = ("flight", "B", "D", "direct", "fork", "clocked", "divert", "blank")
    assert rows.keys() == {f"{sense}/{case}" for sense in (-1, 1) for case in cases}
    watched = (X, L, D, B, FORK, R, T, N, Z, K, P)
    catalogue = load(HERE / "paired_star.json.gz")["trials"]
    controls = load(HERE / "catch_release.json.gz")["rows"]
    old_relay = load(CENTRE / "relay.json.gz")
    funded = {
        "flight": [1940],
        "B": [B],
        "D": [D],
        "direct": [X],
        "fork": [32676965],
        "clocked": [X, 32676965],
        "divert": [1940],
        "blank": [],
    }
    info = {}
    for key, row in rows.items():
        assert set(row) == {
            "origin",
            "science",
            "openingX",
            "openingR",
            "before",
            "capture",
            "paired",
            "admitted",
            "suffix",
            "final",
            "clear",
            "collector",
        }
        s, case = key.split("/")
        assert row["origin"] == funded[case]
        funds = row["origin"]
        src = 32676965 if case == "clocked" else (funds[0] if funds else None)
        science = OPEN["J"]["COLD"]["BASE"]["BASE"]["decode_prefix"](
            row["science"], src
        )
        if case in ("flight", "B", "divert"):
            old = "last" if case == "B" else "flight"
            ref = catalogue[f"{s}/{old}"]
            target = N if case == "divert" else X
            assert row["science"][:-4] == ref["prefixes"]["at_D"] and science[-2:] == [
                D,
                target,
            ]
            assert (
                row["paired"]
                == old_relay[f"original/{s}/{old}/{D}/{target}/after"]["paired"]
            )
        if case == "flight":
            assert science.count(32676965) == 1
            i = science.index(32676965)
            assert i > 0 and science[i-1:i+2] == [32676988, 32676965, FORK]
        if case in ("fork", "clocked"):
            assert science == [32676965, FORK, B, T, B, D, X] + (
                [R] if case == "clocked" else []
            )
        if case == "D":
            assert science == [D, X]
        if case in ("direct", "blank"):
            assert science == []
        writes = bilateral(science)
        assert row["capture"] == {str(u): writes.get(u, "") for u in watched}
        before = OPEN["PRICED"](row["before"], watched)
        admitted = OPEN["PRICED"](row["admitted"], (X, L))
        clear = OPEN["PRICED"](row["clear"], watched)
        assert row["openingX"] == [0, 2 if case == "clocked" else 0]
        assert row["openingR"] == [int(case != "clocked"), 0]
        for u, opening in ((X, row["openingX"]), (R, row["openingR"])):
            credit, debit = local_counts(row["capture"][str(u)])
            recovered = before[u][0] - opening[0] - credit + debit
            assert recovered == funds.count(u)
            assert before[u][1] == (opening[1] + debit) % 3
        at_x = case not in ("blank", "divert")
        assert before[X] == (int(at_x), 0)
        assert admitted == {X: (1 + int(at_x), 0), L: before[L]}
        assert not row["capture"][str(P)]
        slots = relay(row["paired"], before)
        assert {n for n, _ in slots} == {2}
        code = "".join(bit for _, bit in slots)
        assert code == (
            "00000"
            if case in ("direct", "blank")
            else "11111"
            if case == "divert"
            else "00100"
        )
        path = paid_walk(row["suffix"], X)
        expected = {
            "flight": (10, 32676879),
            "fork": (10, 32676879),
            "clocked": (10, 32676879),
            "B": (13, 32676982),
            "D": (12, N),
            "direct": (18, 33358365),
        }
        if at_x:
            assert path[:2] == [X, L] and (len(path) - 1, path[-1]) == expected[case]
        else:
            assert path == []
        sink = (
            not OPEN["J"]["COLD"]["BASE"]["BASE"]["BASE"]["working"](path[-1])
            if path
            else False
        )
        if sink:
            assert case == "direct" and path[-2:] == [33358354, 33358365]
            assert row["collector"] == [
                path[-2],
                path[-1],
                peers(path[-2]).index(path[-1]),
                None,
            ]
        else:
            assert row["collector"] is None
        for u in watched:
            ext = row["suffix"].get(str(u), "")
            assert row["final"][str(u)] == row["capture"][str(u)] + ext
            credit, debit = local_counts(ext)
            n, k = before[u]
            assert clear[u] == (n + int(u == X) + credit - debit, (k + debit) % 3)
        if case in ("flight", "B", "divert", "blank"):
            old = {
                "flight": "flight",
                "B": "last",
                "divert": "flight",
                "blank": "blank",
            }[case]
            assert (
                row["suffix"]
                == controls[f"{s}/{old}/{N if case == 'divert' else X}"]["suffix"]
            )
        info[key] = code, path
    for s in ("1", "-1"):
        actual = rows[f"{s}/flight"]
        fork = rows[f"{s}/fork"]
        pair = rows[f"{s}/clocked"]
        assert len(bytes.fromhex(actual["science"])) > len(
            bytes.fromhex(fork["science"])
        )
        for k in (
            "before",
            "capture",
            "paired",
            "admitted",
            "suffix",
            "final",
            "clear",
        ):
            assert actual[k] == fork[k]
        for k in ("before", "paired", "admitted", "suffix", "clear"):
            assert actual[k] == pair[k]
        for k in ("capture", "final"):
            assert {u for u in watched if actual[k][str(u)] != pair[k][str(u)]} == {
                X,
                R,
            }
        assert actual["capture"][str(X)] == "05" and pair["capture"][str(X)] == "0502"
        # The remote relay records agree even for B and D; the subsequent
        # unrestricted challenges separate them on the registered menu.
        for case in ("B", "D"):
            assert actual["paired"] == rows[f"{s}/{case}"]["paired"]
            assert actual["suffix"] != rows[f"{s}/{case}"]["suffix"]
        # Two observers attain every distinction available to the entire enrolled
        # readout. They need only their final local words, without an epoch flag.
        groups = {}
        shots = [rows[f"{s}/{c}"] for c in cases]
        for c, shot in zip(cases, shots, strict=True):
            pair = tuple(shot["final"][str(u)] for u in (X, FORK))
            groups.setdefault(pair, set()).add(c)
        assert len(groups) == 7
        assert {frozenset(g) for g in groups.values() if len(g) > 1} == {
            frozenset(("flight", "fork"))
        }
        assert max(len({shot["final"][str(u)] for shot in shots}) for u in watched) == 5
    return info


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(load(HERE / "catch_origin.json.gz"))
    print(
        "The six-contact fork source copies all eleven capture/final notebooks, all five relay traces and the complete challenge suffix of the 1940 source."
    )
    print(
        "The clocked local grant copies the later traces. X's funded holding and both local clocks recover its otherwise hidden extra grant."
    )
