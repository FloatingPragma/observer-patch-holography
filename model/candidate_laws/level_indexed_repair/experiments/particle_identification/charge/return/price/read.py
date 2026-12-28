"""Decode every paid stage and price without reading the native engine or its stocks."""

from collections import Counter, deque
from pathlib import Path
import argparse
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from returns import LAUNCHER, packet, calibrate, read_meter, verify, trail  # noqa: E402

A, B, C = 32670746, 32674400, 32674310
METER, WITNESS = 32674353, 32674358


def recovery_route(stage, roster, before):
    stock = before.copy()
    stock.update(stage["grants"])
    active = [u for u, n in stock.items() if n > 1]
    if len(active) != 1:
        if not active:
            assert not stage["books"]
        return None
    u = active[0]
    assert stock[u] == 2
    rows = {int(k): deque(bytes.fromhex(v)) for k, v in stage["books"].items()}
    path = [u]
    while stock[u] > 1:
        side = rows[u].popleft()
        assert 0 <= side < 3
        dest = roster[str(u)][0][side]
        stock[u] -= 1
        path.append(dest)
        if dest // 2 % 257 == 139:
            break
        incoming = rows[dest].popleft()
        assert 3 <= incoming < 6 and roster[str(dest)][1][incoming - 3] == u
        stock[dest] += 1
        u = dest
    assert not any(rows.values())
    return tuple(path)


def opening_prices(stages, offsets):
    opening = {}
    for step in stages:
        for key, word in step["books"].items():
            u = int(key)
            if u in offsets and u not in opening:
                side = next((w % 8 for w in bytes.fromhex(word) if w % 8 < 3), None)
                if side is not None:
                    opening[u] = side
    assert set(opening) == set(offsets)
    return opening


def evaluate():
    original = packet(HERE.parent / "held.json.gz")
    raw = packet(HERE / "books.json.gz")
    ref = packet(HERE.parents[1] / "books.json.gz")
    q, offsets = calibrate(ref)
    assert all(q.get(u, 0) == 0 for u in (A, B, C, METER)) and q[LAUNCHER] == 1
    recovery_sets = Counter()
    observed = []
    examples = {}
    meters = Counter()
    opening_shift = None
    hits = Counter()
    shots = {
        "blank": [],
        "flight": [LAUNCHER],
        "directA": [A],
        "directB": [B],
        "directC": [C],
        "directAB": [A, B],
    }
    intact = {key + "/0" for key in original["cases"]}
    broken = {f"{r}/0/{m}/32670748/1" for r in (0, 1) for m in (1, 2, 3)}
    assert len(intact) == 40 and set(raw["cases"]) == intact | broken
    for priority, roster in enumerate(raw["rosters"]):
        for u in offsets:
            assert roster[str(u)] == ref["rosters"][priority][str(u)]
    for key, case in raw["cases"].items():
        priority, x, mode, fill, cut = map(int, key.split("/"))
        old = original["cases"]["/".join(key.split("/")[:4])]
        roster = raw["rosters"][priority]
        assert case["setup"] == old["setup"]
        initial = Counter(raw["parked"][str(cut)])
        hands = {}
        verify(case["setup"], roster, initial, hands)
        quiet = read_meter(case["shots"]["blank"]["probe"], offsets)
        former = read_meter(old["shots"]["blank"]["probe"], offsets)
        assert quiet == 2 and former == 0
        empty = case["shots"]["blank"]
        new = opening_prices(
            [
                case["setup"],
                empty["flight"],
                empty["recovery"],
                *empty["coins"],
                empty["probe"],
            ],
            offsets,
        )
        old_empty = old["shots"]["blank"]
        previous = opening_prices(
            [old["setup"], old_empty["flight"], old_empty["probe"]], offsets
        )
        changes = {
            u: [previous[u], new[u], (offsets[u][new[u]] - offsets[u][previous[u]]) % 3]
            for u in sorted(offsets)
            if previous[u] != new[u]
        }
        assert sum(row[-1] for row in changes.values()) % 3 == quiet - former
        if opening_shift is None:
            opening_shift = changes
        assert changes == opening_shift
        assert set(case["shots"]) == set(shots)
        for name, shot in case["shots"].items():
            stock = initial.copy()
            last = hands.copy()
            flight = shot["flight"]
            assert flight["grants"] == shots[name]
            if name in ("flight", "blank"):
                assert (
                    flight
                    == old["shots"][str(LAUNCHER) if name == "flight" else "blank"][
                        "flight"
                    ]
                )
            if name == "flight":
                path, _ = trail(flight, roster, initial)
                endpoint = path[-1]
            else:
                endpoint = None
            verify(flight, roster, stock, last)
            occupied = tuple(u for u in (A, B, C) if stock[u])
            rec = shot["recovery"]
            assert rec["grants"] == [A, B, C]
            path = recovery_route(rec, roster, stock)
            payments, lost = verify(rec, roster, stock, last)
            assert lost == int(name == "directC" and mode == 0)
            arrivals = sum(n for (u, v, _), n in payments.items() if v == METER)
            jobs = sum(n for (u, v, _), n in payments.items() if v == WITNESS)
            assert jobs == payments[METER, WITNESS, 0]
            cost = len(shot["coins"])
            assert cost <= 2
            for i, stage in enumerate(shot["coins"]):
                assert jobs == 0 and stage["grants"] == [METER]
                paid, lost = verify(stage, roster, stock, last)
                assert not lost and sum(paid.values()) <= 1
                jobs += paid[METER, WITNESS, 0]
                assert jobs == int(i == cost - 1)
            assert jobs == 1 and stock[WITNESS] == 1 and cost == max(0, 2 - arrivals)
            assert all(stock[u] == 1 for u in offsets)
            verify(shot["probe"], roster, stock, last)
            value = read_meter(shot["probe"], offsets)
            shift = (value - quiet) % 3
            assert shift == int(name == "flight")
            hits[name, cost] += 1
            meters[name, value] += 1
            if name == "flight":
                expected = 2 if mode in (0, 4) or cut else 1
                assert cost == expected
                if mode not in (0, 4):
                    assert occupied == (endpoint,)
                    target = {0: C, 1: A if fill == 32670748 else B}[x]
                    assert endpoint == target
                    length = {A: 13, B: 1, C: 25 if fill == 32670748 else 21}[target]
                    assert len(path) - 1 == (13 if cut else length)
                    if endpoint == C:
                        assert 32670725 in path and 32670748 in path
                        suffix = A if fill == 32670748 else B
                        assert suffix in path
                    assert path[-1] == (raw["cut"] if cut else METER)
                else:
                    assert not occupied and not path
                observed.append(
                    dict(
                        setting=key,
                        endpoint=endpoint,
                        price=cost,
                        rawAssay=value,
                        relativeAssay=shift,
                    )
                )
            if name in ("blank", "directA", "directB", "directAB", "directC"):
                assert (
                    cost
                    == {
                        "blank": 2,
                        "directA": 1 + cut,
                        "directB": 1,
                        "directAB": cut,
                        "directC": 2 if cut or mode in (0, 4) else 1,
                    }[name]
                )
            if path:
                if endpoint == C or name == "directC":
                    recovery_sets[name, fill, x, cut, tuple(path)] += 1
            if priority == 0 and mode == 1:
                examples[f"{x}/{fill}/{cut}/{name}"] = dict(
                    occupied=occupied,
                    route=path,
                    price=cost,
                    rawAssay=value,
                    relativeAssay=shift,
                    coins=[s["books"] for s in shot["coins"]],
                )
    return dict(
        settings=len(raw["cases"]),
        openingHandChanges=opening_shift,
        scientific=observed,
        examples=examples,
        prices={f"{n}/{c}": v for (n, c), v in sorted(hits.items())},
        absoluteAssays={f"{n}/{v}": k for (n, v), k in sorted(meters.items())},
        routesFromC=[
            dict(
                source=n,
                primingPayer=f,
                launcherSetting=x,
                brokenLead=cut,
                route=path,
                cases=c,
            )
            for (n, f, x, cut, path), c in sorted(recovery_sets.items())
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions.")
    output = HERE / "readings.json"
    result = evaluate()
    text = json.dumps(result, indent=2) + "\n"
    if args.record and not output.exists():
        output.write_text(text)
    assert output.read_text() == text
    print(result["settings"], "matched preparations;", result["prices"])
