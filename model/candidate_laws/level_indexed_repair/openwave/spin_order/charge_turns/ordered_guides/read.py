"""Reconstruct route, receiving lane, positive closes and marks from the bilateral books."""

from collections import Counter, defaultdict
import gzip, json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GEOM = run_path(str(HERE / "layout.py"))["GEOM"]


def turn(h, permutation, level):
    # Each cyclic permutation of a parent face rotates its three corner children.
    # Central child 3 keeps that cyclic permutation; at a corner child it is absorbed.
    faces = GEOM["FACES"]
    face, digits = divmod(h, 4**level)
    mapped = [permutation[v] for v in faces[face]]
    target = next(j for j, tri in enumerate(faces) if set(tri) == set(mapped))
    shift = faces[target].index(mapped[0])
    assert all(mapped[i] == faces[target][(i + shift) % 3] for i in range(3))
    for k in reversed(range(level)):
        child = digits // 4**k % 4
        if child != 3:
            digits += ((child + shift) % 3 - child) * 4**k
            break
    return target * 4**level + digits


def audit(level, data):
    d = data["layout"]
    roster = {int(u): v for u, v in data["roster"].items()}
    faces = GEOM["mesh"](level)
    N = len(faces)
    turns = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))[
        "layout"
    ]["turns"]
    _, a, b, ab = map(tuple, turns)
    assert len(set(map(tuple, turns))) == 4 and len(GEOM["TURNS"]) == 60
    assert {a, b, ab} <= GEOM["TURNS"]
    assert all(
        a[a[i]] == b[b[i]] == i and a[b[i]] == b[a[i]] == ab[i] for i in range(12)
    )
    A, B = [[turn(i, op, level) for i in range(N)] for op in (a, b)]
    edges = GEOM["adjacency"](faces)[1].values()
    adjacency = {frozenset(e) for e in edges}
    for perm in A, B:
        assert sorted(perm) == list(range(N)) and all(
            perm[perm[i]] == i for i in range(N)
        )
        assert all(frozenset((perm[u], perm[v])) in adjacency for u, v in edges)
    assert all(A[B[i]] == B[A[i]] for i in range(N))
    x, inlet, w, closer = (d[k] for k in ("x", "source", "witness", "closer"))
    t = A[B[x]]
    p, q, alternate = (d[k] for k in ("p", "q", "p_alt"))
    assert (
        p[0] == q[0] == alternate[0] == x
        and p[-1] == alternate[-1] == A[x]
        and q[-1] == B[x]
    )
    assert len(alternate) == len(p) + 3
    i = next(i for i, (u, v) in enumerate(zip(p, alternate)) if u != v) - 1
    assert (
        i >= 0 and p[: i + 1] == alternate[: i + 1] and p[i + 1 :] == alternate[i + 4 :]
    )
    ring = alternate[i : i + 5]
    corners = set.intersection(*(set(faces[h]) for h in ring))
    assert len(corners) == 1
    (pole,) = corners
    assert {h for h, f in enumerate(faces) if pole in f} == set(ring)
    assert pole < 12
    table = {}
    marked = {0: set(), 1: set()}
    for shape, first in (("short", p), ("detour", alternate)):
        routes = [first + [A[h] for h in q[1:]], q + [B[h] for h in first[1:]]]
        assert routes[0][-1] == routes[1][-1] == t
        assert len(routes[0]) == len(routes[1])
        assert set(routes[0]) & set(routes[1]) == {x, t}
        for route in routes:
            chain = [inlet, *route, w]
            assert len(set(chain)) == len(chain) and closer not in chain
            assert all(frozenset(e) in adjacency for e in zip(chain, chain[1:]))
        ports = []
        for lane in (0, 1):
            by_order = []
            for index, route in enumerate(routes):
                full = [
                    2 * h + (lane ^ (j % 2))
                    for j, h in enumerate([inlet, *route, w], -1)
                ]
                at = full[-1] % 2
                arrival_lane = full[-2] % 2
                assert arrival_lane == lane ^ ((len(route) - 1) % 2)
                if not index:
                    ports.append(arrival_lane)
                assert ports[-1] == arrival_lane
                for mode in ("dark", "stopped", "flight", "marked"):
                    key = f"{shape}/{index}/{lane}/{mode}"
                    archive = data["trials"][key]
                    observed = defaultdict(list)
                    issued, received = Counter(), Counter()
                    for raw_u, tape in archive.items():
                        u = int(raw_u)
                        for word in bytes.fromhex(tape):
                            mark, op = divmod(word, 8)
                            assert op < 6
                            v = roster[u][int(op >= 3)][op % 3]
                            observed[u].append((op < 3, v, mark))
                            (issued if op < 3 else received)[
                                (u, v, mark) if op < 3 else (v, u, mark)
                            ] += 1
                    assert issued == received
                    science = (
                        full
                        if mode in ("flight", "marked")
                        else full[:3]
                        if mode == "stopped"
                        else []
                    )
                    expected = defaultdict(list)

                    def pay(u, v, mark):
                        expected[u].append((True, v, mark))
                        expected[v].append((False, u, mark))

                    ink = 0
                    for u, v in zip(science, science[1:]):
                        if mode == "marked" and u // 2 == A[x]:
                            ink = 4
                        pay(u, v, ink)
                    for k in (0, 1):
                        pay(2 * closer + k, 2 * w + 1 - k, 0)
                    assert dict(expected) == dict(observed)
                    if mode == "flight":
                        by_order.append(
                            (
                                tuple(archive[str(2 * w + k)] for k in (0, 1)),
                                tuple(observed[2 * x + lane]),
                            )
                        )
                    if mode == "marked":
                        assert observed[full[-1]][0] == (
                            False,
                            full[-2],
                            4 if index == 0 else 0,
                        )
                        marked[index].add(observed[full[-1]][0][2])
                assert len(by_order) == index + 1
            assert by_order[0][0] == by_order[1][0] and by_order[0][1] != by_order[1][1]
        table[shape] = (len(routes[0]) - 1, ports)
    assert all(
        a != b for a, b in zip(table["short"][1], table["detour"][1], strict=True)
    )
    assert len(data["trials"]) == 32
    return table, [next(iter(m)) for m in marked.values()]


def main():
    with gzip.open(HERE / "books.json.gz") as f:
        data = json.load(f)
    result = {int(l): audit(int(l), d) for l, d in data.items()}
    assert set(result) == {1, 2, 3}
    replay = json.loads((HERE / "replay.json").read_text())
    assert replay["id"] == "ordered-half-turn-guides" and replay["rows"] == ["OW-07"]
    frames = replay["frames"]
    values = [[item["value"] for item in f["values"]] for f in frames]
    assert all((HERE / f["evidence"]).is_file() for f in frames)

    def joined(items):
        return " / ".join(map(str, items))

    for i, shape in enumerate(("short", "detour")):
        rows = [result[l][0][shape] for l in (1, 2, 3)]
        assert values[i] == [
            joined(length for length, _ in rows),
            joined(lanes[0] for _, lanes in rows),
        ]
    assert all(values[2][0] == joined(marks) for _, marks in result.values())
    assert values[2][1] == str(sum(len(d["trials"]) for d in data.values()))
    print(result)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
