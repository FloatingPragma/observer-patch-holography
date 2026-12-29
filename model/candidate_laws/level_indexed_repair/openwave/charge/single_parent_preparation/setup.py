"""Select one auxiliary preparation for each missing catcher; run the native controls."""

from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent


def plans(primary, singles, priority):
    ring, rim = primary["ring"], primary["rim"]
    src = ring[2]
    group = primary["groups"][priority]
    outgoing = {int(u): doors[0] for u, doors in group["roster"].items()}

    def step(hands, u):
        i = ring.index(u)
        door = hands[i]
        hands[i] = (door + 1) % 3
        return outgoing[u][door]

    def fly(hands, u):
        path = [u]
        while path[-1] in ring:
            path.append(step(hands, path[-1]))
        return path

    cases = {}
    for key, cuts in group["survey"].items():
        stops = {u for u in rim if any(str(u) in c for c in cuts)}
        reachable = {u for u in rim if any(str(u) in w for w in singles[key].values())}
        missing = stops - reachable
        if not missing:
            continue
        [target] = missing
        options = {"settled": [], "parked": []}
        for source_door in (2, 0, 1):
            for donor in ring:
                if donor == src:
                    continue
                hands = list(map(int, key))
                hands[2] = source_door
                auxiliary = [donor]
                while auxiliary[-1] in ring:
                    auxiliary.append(step(hands, auxiliary[-1]))
                    science = fly(hands.copy(), src)
                    parking = auxiliary[-1]
                    if science[-1] != target or parking in science:
                        continue
                    if parking in rim:
                        mode = "settled"
                    elif parking not in stops:
                        mode = "parked"
                    else:
                        continue
                    options[mode].append(
                        (
                            source_door != 2,
                            len(auxiliary),
                            donor,
                            source_door,
                            auxiliary.copy(),
                            science,
                        )
                    )
        assert options["settled"]
        for mode, choices in options.items():
            if choices:
                _, _, donor, door, aux, science = min(choices)
                cases[key + "/" + mode] = (door, donor, aux, science)
    return cases


def acquire(width):
    import runpy
    from dataclasses import replace
    import numpy as np

    lab = runpy.run_path(str(HERE / "acquire.py"))
    base, ring, S, src = (lab[k] for k in ("BASE", "RING", "S", "SOURCE"))
    native = lab["LAB"]["NATIVE"]
    primary = json.loads(gzip.decompress((base / "books.json.gz").read_bytes()))
    singles = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    mesh, ids, stock = lab["MOUNT"]["apparatus"](width)
    result = []
    for pr in range(2):
        receive = mesh.priority
        if pr:
            receive = np.sort(mesh.near, axis=1)
            receive[receive == mesh.sink] = -1
        rows = {}
        for label, (door, donor, aux, science) in plans(
            primary, singles[pr]["rows"], pr
        ).items():
            opening, mode = label.split("/")
            target = science[-1]
            hand = np.zeros_like(mesh.hand)
            hand[[ids[u] for u in ring]] = tuple(map(int, opening))
            hand[ids[src]] = door
            cold = S.Settlement(
                replace(mesh, stock=stock, hand=hand, priority=receive)
            ).advance()
            bank = S.reserve(cold, [ids[donor], ids[src]])

            def record(start):
                return native["delta"](bank, start)

            def release(u, expected):
                start = native["counts"](bank)
                S.advance_reserved(bank, [ids[u]], limit=0)
                if mode == "settled":
                    bank.advance()
                else:
                    for station in expected[:-1]:
                        assert native["mounted"](bank, [ids[station]]) == 0
                return record(start)

            preparation = release(donor, aux)
            before = lab["first_job"](bank, ids, target)
            work = release(src, science)
            after = lab["first_job"](bank, ids, target)
            assert before[0] == 2 and after[0] == 1
            assert bank.stock[ids[aux[-1]]] >= 1
            rows[label] = dict(
                door=door,
                donor=donor,
                prepare=preparation,
                release=work,
                prices=[before, after],
            )
        result.append(rows)
    return result


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    result = acquire(3)
    assert result == acquire(6)
    body = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    destination = HERE / "setup.json.gz"
    if sys.argv[1:] and not destination.exists():
        with destination.open("xb") as stream:
            stream.write(gzip.compress(body, mtime=0))
    assert gzip.decompress(destination.read_bytes()) == body
    print("Paid preparations and source-only follow-ups reproduced on both collars.")
