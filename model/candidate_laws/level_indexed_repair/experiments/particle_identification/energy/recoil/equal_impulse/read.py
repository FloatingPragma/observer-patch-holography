"""Identify the targets before impact, both final particles and the driver recoil."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FOLLOW = run_path(str(HERE.parent / "read.py"))["follow"]


def main():
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        data = json.load(f)
    near = {int(u): v for u, v in data["near"].items()}
    priority = {int(u): v for u, v in data["priority"].items()}
    cases = data["trials"]
    assert len(cases) == 36
    ports = {int(i): p for i, p in data["guide"]["ports"].items()}
    trap = {p["trap"] ^ lane: (i, lane) for i, p in ports.items() for lane in (0, 1)}
    target = ports[0]["donors"][0]
    assert target == 2027
    for mask in range(4):
        payments = data["prices"][str(mask)]
        for lane, ticket in enumerate(payments):
            if not mask & (1 << lane):
                assert ticket is None
            else:
                u, k, v, r, c = ticket
                assert (u, v, c) == (target ^ lane, 2004 ^ lane, 1)
                assert near[u][k] == v and priority[v][r - 3] == u
    paths = {}
    with gzip.open(HERE.parent / "books.json.gz", "rt") as f:
        earlier = json.load(f)["arms"]
    for tag, arm in cases.items():
        mask, left, right = map(int, tag.split("/"))
        states, amb, _, _ = FOLLOW(arm, near, priority)
        assert len(states) == 1 and not amb
        ((ends, routes),) = states
        paths[tag] = dict(zip(arm["donors"], routes, strict=True))
        assert set(ends) == {rt[-1] for rt in routes}
        split = [
            cases[f"{mask & 1}/{left}/0"]["pages"],
            cases[f"{mask & 2}/0/{right}"]["pages"],
        ]
        assert not split[0].keys() & split[1].keys()
        assert arm["pages"] == split[0] | split[1]
        for lane, port in enumerate((left, right)):
            t = target ^ lane
            present = bool(mask & (1 << lane))
            if present:
                route = paths[tag][t]
                assert tuple(u ^ lane for u in route[:4]) == (2027, 2004, 2007, 2000)
                assert trap[route[-1]] == (port, lane)
            if port:
                d = ports[port]["donors"][0] ^ lane
                assert trap[paths[tag][d][-1]] == (0 if present else port, lane)
            expected = (
                earlier[f"same/0,{port}/00"]
                if present and port
                else earlier[f"solo/A/{port if port else 0}/0"]
                if present or port
                else earlier["sham"]
            )
            mirror = {str(int(k) ^ lane): v for k, v in expected["pages"].items()}
            assert split[lane] == mirror
    weights = {0: 0, 2: 1, 4: -1}
    for mask in (1, 2, 3):
        for a in (0, 2, 4):
            for b in (0, 2, 4):
                tag = f"{mask}/{a}/{b}"
                xs = [
                    weights[trap[paths[tag][target ^ i][-1]][0]]
                    for i in (0, 1)
                    if mask & (1 << i)
                ]
                mean = Fraction(sum(xs), len(xs))
                var = Fraction(sum(x * x for x in xs), len(xs)) - mean**2
                if mask == 3:
                    assert (mean, var) == (
                        Fraction(weights[a] + weights[b], 2),
                        Fraction((weights[a] - weights[b]) ** 2, 4),
                    )
    for i in (2, 4):
        driver = ports[i]["donors"][0]
        for mask in (1, 3):
            assert paths[f"{mask}/{i}/0"][driver] == paths[f"1/{i}/0"][driver]
            assert paths[f"{mask}/{i}/0"][target] == paths[f"1/{i}/0"][target]
        # Every admissible additive function of a register or a whole neighbour pair
        # cancels if the signed histogram of its arbitrary record arguments vanishes.
        group = [cases[tag] for tag in (f"3/{i}/0", "3/0/0", f"1/{i}/0", "1/0/0")]
        touched = {
            u for arm in group for u in (*map(int, arm["pages"]), *arm["donors"])
        }
        regions = {(u,) for u in touched}
        edges = {tuple(sorted((u, v))) for u in touched for v in near[u]}
        for region in regions | edges:
            counts = Counter()
            for sign, row in zip((1, -1, -1, 1), group, strict=True):
                signature = tuple(
                    (row["donors"].count(u), row["pages"].get(str(u), ""))
                    for u in region
                )
                counts[signature] += sign
            assert not any(counts.values())
        fork = {2: 1896, 4: 1960}[i]

        def joined(row):
            b = row["pages"]
            return sum(
                w >= 3 for w in bytes.fromhex(b.get(str(fork), ""))
            ) >= 2 and bool(b.get(str(fork ^ 1)))

        assert [bool(joined(row)) for row in group] == [True, False, False, False]
        print(
            f"Inlet {i}: driver to 2002, target to {ports[i]['trap']}, companion to 2003. "
            f"Four-run balance cancels {len(regions)} register and {len(edges)} bond records; "
            f"joint report at {fork}/{fork ^ 1} distinguishes the doubly loaded hit."
        )
    receiver = ports[0]["trap"]
    for key, row in data["pilots"].items():
        m, i = map(int, key.split("/"))
        flight = cases[f"{m}/{i}/0"]
        for u, page in flight["pages"].items():
            if int(u) != receiver:
                assert row["pages"][u] == page
        standard = data["pilot"][-2]
        incoming = [
            priority[receiver][w - 3]
            for w in bytes.fromhex(row["pages"][str(receiver)])
            if w >= 3
        ]
        expected = (
            [2007, standard] if i and m else [standard, 2007] if m else [standard]
        )
        assert incoming == expected
        for a, b in zip(data["pilot"], data["pilot"][1:]):
            assert any(
                w < 3 and near[a][w] == b for w in bytes.fromhex(row["pages"][str(a)])
            )
    assert len(data["pilots"]) == 9
    print(
        "All 36 free flights uniquely assigned. Driver reaches 2002 before pilot 1837 "
        "for each loaded hit; the solo target arrives after the pilot."
    )


if __name__ == "__main__":
    assert __debug__
    main()
