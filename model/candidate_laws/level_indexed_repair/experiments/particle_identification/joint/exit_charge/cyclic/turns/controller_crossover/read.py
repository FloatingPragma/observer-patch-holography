"""Decode each panel in isolation and trace every paid contact in the crossover."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "opposite_read.py"))
THREE = PRIOR["LAB"]
LAB = THREE["LAB"]


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def blind_read(mount, pages, side):
    """Input consists solely of this panel's six books and the registered mount."""
    triples = []
    for j, (_, arms) in enumerate(mount["layout"]):
        pair = arms[2 * side : 2 * side + 2]
        positions = []
        for index, receiver, pilot in pair:
            priority = mount["roster"][str(receiver)][1]
            mark = 3 + priority.index(pilot)
            arrival = 3 + priority.index(mount["rims"][j][index])
            page = bytes.fromhex(pages[str(receiver)])
            assert len(page) == 8 and page.count(mark) == 7 and page.count(arrival) == 1
            positions.append(page.index(arrival))
        if j:
            table = [
                tuple(map(int, row[4][2 * side : 2 * side + 2])) for row in LAB["OPEN"]
            ]
        else:
            table = THREE["GROUP"]["LAB"]["PREDICTED"][side]
        key = tuple(positions)
        triples.append(table.index(key) if key in table else key)
    return tuple(triples)


def groups(mount):
    result = []
    for j, ((ring, arms), rim) in enumerate(
        zip(mount["layout"], mount["rims"], strict=True)
    ):
        sites = set(ring + rim)
        pilots = [p for _, _, p in arms] + (mount["pilots"] if j == 0 else [])
        for p in pilots:
            sites.add(p)
            sites.update(mount["roster"][str(p)][0])
        sites.update(v for _, v, _ in arms)
        result.append(sites)
    assert list(map(len, result)) == [34, 28, 28]
    assert sum(map(len, result)) == len(set.union(*result)) == len(mount["roster"])
    assert set.union(*result) == set(map(int, mount["roster"]))
    return result


def follow(mount, cases, key, word, regions):
    case = cases[key]
    book = LAB["Ledger"](mount, case)
    rings = [
        LAB["Ring"](book, ring, rim)
        for (ring, _), rim in zip(mount["layout"], mount["rims"], strict=True)
    ]
    first = rings[0]
    for _ in range(3):
        first.stop("2")
    for ring, opening in zip(rings[1:], ("02234", "022345"), strict=True):
        for digit in opening:
            ring.flight(digit)
        assert ring.done()

    start = book.sent.copy()
    grants = [[], [], []]
    orders = []
    for letter in word:
        if letter == "A":
            grants[0].append(first.stop("2"))
            continue
        assert letter == "B"
        book.mark(mount["pilots"])
        exits = []
        for digit in "301542":
            exits.append(first.flight(digit))
            book.mark(mount["pilots"])
        assert sorted(exits) == list(range(6))
        a, b = exits.index(0) + 1, exits.index(3) + 1
        order = "U" * ((a + b - 1) % 3) + "V" * ((a - b + 1) % 3)
        orders.append([a, b, order])
        grants[0].extend(("301542", first.stop("5")))
        if case["feedback"]:
            for command in order:
                for j, ring in enumerate(rings[1:], 1):
                    grants[j].append(ring.blocks(command))

    assert orders == case["requests"]
    if case["replay"]:
        assert not case["feedback"]
    for recording in case["replay"]:
        assert cases[recording]["feedback"] and not cases[recording]["replay"]
        for j, ring in enumerate(rings[1:], 1):
            tape = cases[recording]["driveGrants"][j]
            for digit in tape:
                ring.flight(digit)
            grants[j].append(tape)
    tapes = ["".join(parts) for parts in grants]
    assert tapes == case["driveGrants"]
    sent = book.sent - start
    transfers = [sum(sent[u] for u in region) for region in regions]
    admissions = list(map(len, tapes))
    admissions[0] += 42 * len(orders)  # seven marks by two pilots paying three each
    assert [sum(admissions), sum(transfers)] == case["driveDose"]

    for j, (ring, (_, arms)) in enumerate(zip(rings, mount["layout"], strict=True)):
        assert all(not book.count[v] for _, v, _ in arms)
        ports = {i: v for i, v, _ in arms}
        pilots = [p for _, _, p in arms]
        book.mark(pilots)
        exits = []
        for digit in "103245" if j else "012345":
            i = ring.flight(digit)
            exits.append(i)
            if i in ports:
                assert book.pay(ring.rim[i]) == ports[i]
            book.mark(pilots)
        assert sorted(exits) == list(range(6))
    assert dict(book.count) == {u: len(page) for u, page in book.pages.items()}
    return list(zip(admissions, transfers, strict=True))


def main():
    d = archive(HERE / "books.json.gz")
    mount, cases, words = d["mount"], d["cases"], d["words"]
    panels = [
        [str(v) for _, arms in mount["layout"] for _, v, _ in arms[2 * s : 2 * s + 2]]
        for s in (0, 1)
    ]
    assert len(set(panels[0]) | set(panels[1])) == 12
    results = {
        name: [
            blind_read(mount, {v: case["books"][v] for v in panel}, s)
            for s, panel in enumerate(panels)
        ]
        for name, case in cases.items()
    }

    ordinary, central = (4, 0, 1), (4, 4, 7)
    centre_keys = {"central", "idle-central", "central-central", "identity-central"}
    ordinary_keys = {
        "identity",
        "idle",
        "central-off",
        "identity-off",
        "idle-identity",
        "central-identity",
        "identity-identity",
        "twice",
        "idle-twice",
    }
    assert set(cases) == centre_keys | ordinary_keys | {"idle-repeat"}
    for name, case in cases.items():
        source, separator, suffix = name.partition("-")
        assert case["source"] == source and case["feedback"] == (not separator)
        expected = [] if suffix in ("", "off") else [suffix]
        if suffix == "repeat":
            expected = ["central", "central"]
        assert case["replay"] == expected
    for name in centre_keys:
        assert results[name] == [central, central]
    for name in ordinary_keys:
        assert results[name] == [ordinary, ordinary]
    assert results["idle-repeat"] == [(4, 7, 7), (4, 7, (5, 3))]

    # Prospective calibration from the earlier Level 2 graph, independent of this mount.
    prior = archive(HERE.parent / "opposite.json.gz")
    for side in (0, 1):
        graph, openings = PRIOR["graph"](
            {
                w: THREE["panel"](prior["mount"], c["books"], side)
                for w, c in prior["offsets"]["00"].items()
            }
        )
        for x in openings:
            walk = PRIOR["walk"]
            assert (
                walk(graph, x, words["identity"]) == walk(graph, x, words["twice"]) == x
            )
            assert walk(graph, x, words["central"]) == walk(graph, x, "BBBBB") != x
    assert Counter(words["central"]) == Counter(words["identity"]) == {"A": 6, "B": 8}
    assert words["twice"] == words["central"] * 2 and not words["idle"]
    regions = groups(mount)
    doses = {
        name: follow(mount, cases, name, words[case["source"]], regions)
        for name, case in cases.items()
    }
    assert doses["central"] == [(520, 888), (942, 2826), (884, 2652)]
    assert doses["identity"] == [(520, 888), (866, 2598), (960, 2880)]

    assert cases["twice"]["requests"] == 2 * cases["central"]["requests"]
    assert cases["idle-repeat"]["driveDose"] == [3652, 10962]
    assert cases["idle-twice"]["driveDose"] == [3872, 11616]
    assert cases["twice"]["driveDose"] == [4912, 13392]
    for j in (1, 2):
        assert (
            cases["twice"]["driveGrants"][j] != 2 * cases["central"]["driveGrants"][j]
        )

    def local(case, sites):
        return tuple(cases[case]["books"].get(str(u), "") for u in sorted(sites))

    for key, case in cases.items():
        assert local(key, regions[0]) == local(case["source"], regions[0])
        if not case["feedback"] and len(case["replay"]) <= 1:
            tape = case["replay"][0] if case["replay"] else "idle"
            for region in regions[1:]:
                assert local(key, region) == local(tape, region)
    assert local("central", regions[0]) != local("identity", regions[0])
    print(
        "14 paid histories. Two independent panels. All three local books factor by drive."
    )
    print(
        "Matched central and identity drives: 2,346 grants and 6,366 paid contacts each."
    )
    print(
        "Whole two-pass tape restores (4,0,1); a repeated first-pass tape exits the calibration."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
