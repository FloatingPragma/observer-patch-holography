"""Check depth transfer of the six-mouth inquiry and the retained emitter's ground books."""

from ast import Assign, Name, literal_eval, parse
from functools import cache
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
REFERENCE = 202


def load(p):
    with gzip.open(HERE / p, "rt") as f:
        return json.load(f)


# Use the reference screen's oriented root ordering and the independent
# recursive side reader; no complete screen allocation is required.
faces = next(
    literal_eval(n.value)
    for n in parse((LAW / "screen.py").read_text()).body
    if isinstance(n, Assign)
    and isinstance(n.targets[0], Name)
    and n.targets[0].id == "FACES"
)
ends = {
    (a, face[(k + 1) % 3]): (h, k)
    for h, face in enumerate(faces)
    for k, a in enumerate(face)
}
roots = [[ends[face[(k + 1) % 3], a] for k, a in enumerate(face)] for face in faces]
cfg = {
    key: [[x[idx] for x in row] for row in roots]
    for idx, key in enumerate(("root_neighbor", "root_reciprocal_slot"))
}
peer = runpy.run_path(
    str(LAW.parents[1] / "experiments/mamenas_visser_formation/reader.py")
)["peer"]


@cache
def door(level, u, k):
    v, b = peer(cfg, level, u // 2, k)
    return 2 * v + 1 - u % 2, b


source_homes = load("outlets/full/books.json.gz")["geometry"]["protectedSources"]


@cache
def protected(level):
    # The seed-1 source fractions are dyadic, exact in the depth-202 archive.
    return {
        0,
        door(level, 0, 1)[0] // 2,
        *(h * 4**level // 4**REFERENCE for h in source_homes),
    }


def drains(level, u):
    return u // 2 % 257 == 139 and u // 2 not in protected(level)


def optical(u, level):
    root, tail = divmod(u // 2, 4**202)
    assert root in (0, 1, 2) and tail < 4**level
    return 2 * (root * 4**level + tail) + u % 2


def fixed(u, level):
    assert u // 2 < 20 * 4**level
    return u


def compare(r, level, image):
    changed = set()
    all_sites = set()
    for u, ds in r.items():
        all_sites.update([u, *ds])
        for k, v in enumerate(ds):
            target, back = door(REFERENCE, u, k)
            assert target == v and door(REFERENCE, v, back) == (u, k)
            assert door(level, image(u, level), k) == (image(v, level), back)
            assert door(level, image(v, level), back) == (image(u, level), k)
        for v in (u, *ds):
            if drains(level, image(v, level)) != drains(REFERENCE, v):
                changed.add(v)
    assert sorted(image(u, level) for u in all_sites) == [
        image(u, level) for u in sorted(all_sites)
    ]
    return changed


def named_sites(row):
    # All physical register names on this interior-tile mounting exceed 30M.
    if isinstance(row, dict):
        sites = {
            int(k)
            for k in row
            if isinstance(k, str) and k.isdecimal() and int(k) > 30_000_000
        }
        for value in row.values():
            sites.update(named_sites(value))
        return sites
    if isinstance(row, list):
        return set().union(*(named_sites(v) for v in row))
    if isinstance(row, int) and row > 30_000_000:
        return {row}
    return set()


def main():
    data = load("photon/three_apertures/transverse/output/books.json.gz")
    r = {int(k): v for k, v in data["rosters"].items()}
    assert len(data["query"]) == 24 and all(
        all(int(u) in r for u in row) for row in data["query"].values()
    )
    homes = {u // 2 for u in r} | {v // 2 for vs in r.values() for v in vs}
    assert len(homes) == 768 and max(h % 4**202 for h in homes) == 4**5 - 1
    assert min((h * 4**10 // 4**202) % 4**10 for h in source_homes) > 4**5 - 1
    # Any route crossing a root at depth 5 must use an edge incident to
    # corner zero: the opposite edge leads to a face outside the observed set.
    for home in {h // 4**202 for h in homes}:
        assert faces[home][0] == 0 and roots[home][0][1] == 2 and roots[home][2][1] == 0
        assert roots[home][1][0] not in {0, 1, 2}
    assert pow(4, 8, 257) == 1
    nochange = []
    for level in (*range(5, 18), 18, 194, 201, 202, 210):
        changes = compare(r, level, optical)
        if not changes:
            nochange.append(level)
        if level == 201:
            changed_201 = changes
    assert set((10, 18, 194, 202, 210)) <= set(nochange)
    # Filtering a silent neighbour can change a raw receiving slot even
    # when every physical payer, payment and ordering stays unchanged.
    uses = {
        (int(u), op)
        for row in data["query"].values()
        for u, w in row.items()
        for op in bytes.fromhex(w)
    }
    paid = {r[u][op] for u, op in uses if op < 3}
    surviving = []
    for level in range(10, 18):
        if all(drains(level, optical(u, level)) == drains(REFERENCE, u) for u in paid):
            renumbered = set()
            for u, op in uses:
                if op < 3:
                    continue
                original = sorted(v for v in r[u] if not drains(REFERENCE, v))
                changed = sorted(
                    v for v in r[u] if not drains(level, optical(v, level))
                )
                if changed.index(original[op - 3]) != op - 3:
                    renumbered.add((u, op))
            assert len(renumbered) == (0 if level == 10 else 2)
            assert not any(u == 160 for u, _ in renumbered)
            surviving.append(level % 8)
    assert sorted(surviving) == [2, 3, 7]
    print(
        "All 24 actual contact histories and receiver 160 agree in classes 2, 3, 7 modulo 8."
    )
    # Find a realized receipt whose recipient would be drained at 201. A
    # change of some unvisited door's residue alone would not force a record difference.
    records = data["query"]["0/1/1"]
    witnesses = sorted(
        u
        for u in changed_201
        if str(u) in records
        and any(v >= 3 for v in bytes.fromhex(records[str(u)]))
        and drains(201, optical(u, 201))
    )
    assert witnesses
    u = witnesses[0]
    assert (divmod(u // 2, 4**202), u % 2) == ((1, 135), 0)
    print(
        "Inquiry: checked all",
        len(r),
        "author rosters. Unchanged tested levels",
        nochange,
    )
    print("New 201 collector with an actual 202 receipt:", u, "->", optical(u, 201))
    calibration = load("joint/recurring_charge/books.json.gz")
    retained = load("joint/target_sign/transport/interference/retained/books.json.gz")
    rosters = [x["roster"] for x in calibration["panels"] if not x["gap"]]
    assert (
        len(retained) == 24
        and len(calibration["reporters"]) == 85
        and len(calibration["support"]) == 36
    )
    named = (
        named_sites(retained)
        | set(calibration["reporters"])
        | set(calibration["support"])
    )
    readiness = load(
        "joint/target_sign/transport/interference/retained/readiness/books.json.gz"
    )
    assert [run["roster"] for run in readiness] == rosters
    assert all(
        len(run["cases"]) == 19 and named_sites(run["cases"]) <= named
        for run in readiness
    )
    assert max(int(u) // 2 for u in rosters[0]) < min(
        h * 4**13 // 4**202 for h in source_homes
    )
    for orientation, roster in enumerate(rosters):
        sr = {int(u): ds for u, (ds, p) in roster.items()}
        # The recursive reader never consults even its root face in these
        # last ten digits, including the neighbour's reciprocal contact.
        for u, ds in sr.items():
            tile, tail = divmod(u // 2, 4**10)
            for k, v in enumerate(ds):
                other, back = peer({}, 10, tail, k)
                assert v == 2 * (tile * 4**10 + other) + 1 - u % 2
                assert peer({}, 10, other, back) == (tail, k)
        assert named <= sr.keys()
        for level in (10, 11, 12, 13, 18, 201, 202, 210):
            assert not compare(sr, level, fixed)
            for u, (ds, pri) in roster.items():
                assert pri == sorted(
                    (v for v in ds if not drains(level, v)), reverse=bool(orientation)
                )
    print(
        "Retained emitter: identical geometry and priorities on",
        len(sr),
        "rosters, including",
        len(named),
        "actually named/assayed sites.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
