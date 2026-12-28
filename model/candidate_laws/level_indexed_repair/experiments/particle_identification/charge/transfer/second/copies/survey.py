"""Separate orientation-equivalent readings from empty-apparatus location tests."""

from collections import Counter
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
CHARGE = HERE.parents[2]
sys.path.insert(0, str(HERE.parent))
from score import Q, book  # noqa: E402

geometry = runpy.run_path(str(CHARGE / "neighbourhood/check.py"))
contacts, working = geometry["contacts"], geometry["working"]
TESTS = (44, 237, 240, 261, 413)


def circle(j, first):
    doors = contacts(j)
    k = doors.index(first)
    return doors[k:] + doors[:k]


def chart(group):
    s, u = group[:2]
    names = [s]
    parent = {s: u}
    depth = {s: 0}
    # Chart radii count geometric contacts, including collector addresses.
    for j in names:
        if depth[j] == 18:
            break
        for v in circle(j, parent[j]):
            if v not in parent:
                names.append(v)
                parent[v] = j
                depth[v] = depth[j] + 1
    index = {j: k for k, j in enumerate(names)}
    assert tuple(index[j] for j in group) == (0, 1, 4, 10, 9, 11, 20, 32, 19, 18)
    assert tuple(depth[names[k]] for k in TESTS) == (5, 13, 13, 13, 17)
    edges = tuple(
        tuple(index[v] for v in circle(j, parent[j])) for j in names if depth[j] <= 17
    )
    return names, index, parent, depth, edges


def verify_guides(groups):
    # Re-enumerate the specified two oriented relays and six-edge loop.
    sources = book(CHARGE / "books.json.gz")
    found = set()
    for u in set(sources["sites"]) - Q.keys():
        for s in contacts(u):
            _, t, x = circle(u, s)
            if s not in Q or t not in Q or x in Q:
                continue
            _, b, z = circle(t, u)
            _, w, y = circle(b, t)
            if w not in Q or w == s or y in Q:
                continue
            for p in contacts(z):
                for r in set(contacts(y)) & set(contacts(p)):
                    for end in set(contacts(w)) - set(contacts(s)) - {b}:
                        group = (s, u, t, b, w, z, p, r, y, end)
                        if len(set(group)) < 10 or any(j in Q for j in group[5:]):
                            continue
                        if all(working(v) for j in group[:-1] for v in contacts(j)):
                            found.add(group)
    assert len(found) == 6 and found == set(map(tuple, groups))

    # Positions of the signed triples in the ordered calibration triangle.
    distances = []
    for hole in sources["outlets"]:
        levels = {hole: 0}
        frontier = [hole]
        for j in frontier:
            if levels[j] == 17:
                break
            for v in contacts(j):
                if v not in levels:
                    levels[v] = levels[j] + 1
                    frontier.append(v)
        distances.append(levels)
    assert len(distances) == 3
    for sign, seed in [
        (1, ((15, 9, 11), (17, 7, 11), (17, 9, 9))),
        (2, ((5, 15, 15), (5, 17, 13), (3, 17, 15))),
    ]:
        observed = {
            tuple(tuple(d[j] for d in distances) for j in g[:5:2])
            for g in groups
            if Q[g[0]] == sign
        }
        assert observed == {tuple(row[i:] + row[:i] for row in seed) for i in range(3)}


def response(row, roster, index):
    # Retain scientific directions, partner identities and local word order.
    # Holders' price schedules use cumulative grants, target, occurrence and
    # payer credit. Exclude payee clocks during the disposable lab challenges,
    # whose order is selected by the operator by sorting physical addresses.
    def costs(rows):
        return tuple(
            sorted(
                (
                    index[int(name)],
                    tuple(
                        (funds, index[v], ordinal, cu)
                        for funds, k, ordinal, cu, v, slot, cv in series
                    ),
                )
                for name, series in rows.items()
            )
        )

    def actions(cut):
        return tuple(
            sorted(
                (
                    index[int(name)],
                    tuple(
                        (int(a >= 3), index[roster[name][int(a >= 3)][a % 3]])
                        for a in bytes.fromhex(raw)
                    ),
                )
                for name, raw in cut["entries"].items()
            )
        )

    return (
        tuple(index[j] for j in row["grants"]),
        costs(row["cold"]),
        costs(row["admission"]),
        tuple((actions(cut), costs(cut["panel"])) for cut in row["cuts"]),
    )


def probe(archive, i, chart_data):
    names, index, parent, depth, edges = chart_data
    bits = []
    for k, n in enumerate(TESTS):
        a = names[n]
        d = parent[a]
        _, b, c = circle(d, a)
        assert all(map(working, (b, c, d)))
        assert archive["settings"][i][k] == [d, a]
        for order, roster in enumerate(archive["rosters"]):
            blank = archive["books"][f"{i}/{k}/{order}/0"]
            assert blank == {"books": {}, "grants": []}
            row = archive["books"][f"{i}/{k}/{order}/6"]
            assert row["grants"] == [d] * 6
            sent, got = Counter(), Counter()
            for name, raw in row["books"].items():
                j = int(name)
                doors, payers = roster[name]
                assert working(j) and tuple(doors) == contacts(j)
                assert payers == sorted(
                    (v for v in doors if working(v)), reverse=bool(order)
                )
                for word in bytes.fromhex(raw):
                    assert word < 6
                    if word < 3:
                        sent[j, doors[word]] += 1
                    else:
                        got[payers[word - 3], j] += 1
            assert (
                Counter({edge: m for edge, m in sent.items() if working(edge[1])})
                == got
            )
            doors, payers = roster[str(d)]
            series = bytes.fromhex(row["books"][str(d)])
            assert [doors[v] for v in series[:5]] == [a, b, c, a, b]
            intake = [payers[v - 3] for v in series if v >= 3]
            assert len(intake) >= 2
            pair = set(intake[:2])
            assert pair == ({a, b} if working(a) else {b, c})
            if not order:
                bits.append(str(int(a in pair)))
    return "".join(bits)


def main():
    original = book(HERE.parent / "books.json.gz")
    groups = original["guides"]
    verify_guides(groups)
    frames = [chart(g) for g in groups]
    assert len({frame[-1] for frame in frames}) == 1
    for data in (original, book(HERE.parent / "neutral.json.gz")):
        assert data["guides"] == groups
        for setting in {key.split("/")[-1] for key in data["cases"]}:
            readings = [
                response(data["cases"][f"{i}/{p}/{setting}"], roster, frame[1])
                for i, frame in enumerate(frames)
                for p, roster in enumerate(data["rosters"])
            ]
            assert len(readings) == 12 and len(set(readings)) == 1
    counts = []
    for radius in range(18):
        keys = {
            tuple(working(j) for j in names if depth[j] <= radius)
            for names, _, _, depth, _ in frames
        }
        counts.append(len(keys))
    assert counts == [1] * 5 + [2] * 8 + [5] * 4 + [6]
    archive = book(HERE / "books.json.gz")
    assert len(archive["books"]) == 120
    codes = [probe(archive, i, frame) for i, frame in enumerate(frames)]
    assert codes == ["10111", "01111", "01011", "11110", "01101", "11111"]
    assert all(
        (code[0] == "1") == (Q[g[0]] == 1)
        for g, code in zip(groups, codes, strict=True)
    )
    print(
        "Two cyclic triples. One oriented response per setting on 132 transfer trials."
    )
    print("Empty location probes, including blanks and priorities:", codes)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
