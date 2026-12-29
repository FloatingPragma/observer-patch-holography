"""Replay the two listeners' catch test without using the source or X's holding."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BRIDGE = run_path(str(HERE / "bridge.py"))
load, replay, priced, pair, train, D, X, B, ALL = (
    BRIDGE[k]
    for k in ("load", "replay", "priced", "pair", "train", "D", "X", "B", "ALL")
)
BASE = BRIDGE["PAR"]["BASE"]
FIELD = run_path(str(BASE["OPT"] / "catch_field_read.py"))


def turns(held):
    # A transfer changes the ready-door contribution by payer minus payee.
    workers = (D, X) if held else (D, X, B)
    gains = {D: 1, X: 3, B: 0, BASE["L"]: 8, BASE["T"]: -1}
    offsets = {D: (0, 1, 2), X: (0, -5, -3), B: (0, 1, 0)}
    for u in workers:
        for k, v in enumerate(BASE["peers"](u)):
            assert offsets[u][(k + 1) % 3] - offsets[u][k] == gains[u] - gains.get(v, 0)

    def send(s, u):
        ready = dict(zip(workers, s, strict=True))
        while u in ready:
            v = BASE["peers"](u)[ready[u]]
            ready[u] = (ready[u] + 1) % 3
            u = v
        return tuple(ready.values())

    s = (0, 0, 2)[: len(workers)]
    recurrent = set()
    while s not in recurrent:
        recurrent.add(s)
        s = send(s, X)
    assert len(recurrent) == (8 if held else 21)
    possible = set(product(range(3), repeat=len(workers)))
    assert any(s not in recurrent for s in possible)
    assert {send(s, D) for s in possible} == recurrent
    assert all(send(s, u) in recurrent for u in workers for s in recurrent)
    return offsets, workers


def verify():
    field = load(BASE["OPT"] / "catch_field.json.gz")
    FIELD["verify"](field)
    data = load(HERE / "doors.json.gz")
    assert set(data["optical"]) == set(field["rows"]) and len(field["rows"]) == 36
    assert set(data["controls"]) == {"".join(t) for t in product("012", repeat=3)}
    for held in (False, True):
        key = "held" if held else "working"
        refs = (
            load(HERE / "bridge.json.gz")["held"]["records"]
            if held
            else load(HERE / "parity.json.gz")["records"]
        )
        measure = train(refs, held)
        offsets, workers = turns(held)
        references = {}
        for doors, cases in data["controls"].items():
            arm = cases[key]
            opening = priced(arm["opening"], ALL)
            assert [opening[u] for u in (D, X, B)] == [
                (1, int(doors[0])),
                (0, int(doors[1])),
                (1, int(doors[2])),
            ]
            assert set(arm["records"]) == {"XD", "XXD"}
            for dose, row in arm["records"].items():
                replay(arm["opening"], row, dose, held=held)
            blank = measure(arm["records"]["XD"])
            assert blank == 1 + sum(offsets[u][opening[u][1]] for u in workers)
            assert measure(arm["records"]["XXD"]) - blank == 3
            references[doors] = blank

        # Only the reference selection sees a door setting. Each difference
        # is computed from the L and T records before checking any landing.
        assert references["002"] == 1 and references["022"] == -2
        assert references["002"] - references["022"] == 3
        assert (
            measure(data["controls"]["022"][key]["records"]["XXD"]) - references["002"]
            == 0
        )
        outputs = {}
        for case, arms in data["optical"].items():
            arm = arms[key]
            opening = priced(arm["opening"], ALL)
            doors = "".join(str(opening[u][1]) for u in (D, X, B))
            reads = arm["records"]
            assert set(reads) == {"X", "XD"}
            outputs[case] = measure(reads["XD"]) - references[doors]
        counts = Counter()
        for case, score in outputs.items():
            arm = data["optical"][case][key]
            original = field["rows"][case]
            assert all(
                arm["opening"][str(u)] == original["caught"][str(u)] for u in (X, D, B)
            )
            for dose, row in arm["records"].items():
                replay(arm["opening"], row, dose, held=held)
            lit = original["landing"] == FIELD["OPEN"]["ticket"](D, X)
            assert score == 3 * lit
            if lit:
                single = arm["records"]["X"]
                nominal = measure(single)
                assert nominal in (0, 3)
                assert pair(single, held) == pair(refs["X" * (nominal // 3)], held)
                counts["fixed", nominal] += 1
                assert nominal == 3 * (original["pay"][:2] == [X, BASE["L"]])
            counts["paired", score] += 1
        assert counts == Counter(
            {("fixed", 0): 28, ("fixed", 3): 4, ("paired", 0): 4, ("paired", 3): 32}
        )
        print(key, "27 matched pairs, fixed 4/32, matched 32/32, negatives 4/4")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
