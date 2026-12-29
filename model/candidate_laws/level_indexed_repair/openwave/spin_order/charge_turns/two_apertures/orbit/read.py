"""Join the paid arcs and infer which checkpoint issued after each turn."""

from collections import deque
from fractions import Fraction as F
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PRIOR = runpy.run_path(str(HERE.parent / "read.py"))


def refined_rotation(faces, turn, level=3):
    """Refine triangles and turn their edge midpoints using only incidence."""
    triangles = list(faces)
    vertices = list(turn)
    for _ in range(level):
        edges = sorted(
            {tuple(sorted((f[k], f[(k + 1) % 3]))) for f in triangles for k in range(3)}
        )
        midpoint = {e: len(vertices) + j for j, e in enumerate(edges)}
        rotated = [
            midpoint[tuple(sorted((vertices[a], vertices[b])))] for a, b in edges
        ]
        vertices.extend(rotated)
        children = []
        for a, b, c in triangles:
            x, y, z = (midpoint[tuple(sorted(e))] for e in ((a, b), (b, c), (c, a)))
            children.extend(((a, x, z), (b, y, x), (c, z, y), (x, y, z)))
        triangles = children
    face_id = {frozenset(f): j for j, f in enumerate(triangles)}
    rotated_home = [face_id[frozenset(vertices[x] for x in f)] for f in triangles]
    return triangles, rotated_home


def flight(pages, roster, u, triangles):
    words = {int(h): deque(bytes.fromhex(word)) for h, word in pages.items()}
    route = [u]
    while words[u]:
        side = words[u].popleft()
        assert 0 <= side < 3
        v = roster[str(u)][0][side]
        assert v % 2 != u % 2
        edge = {triangles[u // 2][side], triangles[u // 2][(side + 1) % 3]}
        assert edge == set(triangles[u // 2]) & set(triangles[v // 2])
        slot = words[v].popleft() - 3
        assert 0 <= slot < 3 and roster[str(v)][1][slot] == u
        route.append(v)
        u = v
    assert all(not q for q in words.values())
    return route


def compare():
    data = PRIOR["load"](HERE / "books.json.gz")
    old = PRIOR["load"](PRIOR["OLD"] / "books.json.gz")["design"]
    turn, flags = data["turn"], data["flags"]
    faces, group, stars = PRIOR["PRIOR"]["group_and_stars"]()
    assert tuple(turn) in group and turn == old["turn"]
    assert flags == [u // 2 for u in old["gates"]]
    triangles, rotate = refined_rotation(faces, turn)
    landmark, successor, predecessor, segment_size = {}, {}, {}, {}
    for v, segment, ring in data["cycles"]:
        stride = len(segment) - 1
        assert (
            stride % 2 == 1
            and len(ring) == 5 * stride
            and segment == ring[: stride + 1]
        )
        assert len(set(ring)) == len(ring) and not set(ring) & successor.keys()
        for i, h in enumerate(ring):
            assert rotate[h] == ring[(i + stride) % len(ring)]
            assert (
                len(set(triangles[h]) & set(triangles[ring[(i + 1) % len(ring)]])) == 2
            )
            successor[h] = ring[(i + 1) % len(ring)]
            predecessor[h] = ring[i - 1]
            segment_size[h] = stride
        assert flags[v] == ring[0]
        for k in range(5):
            h = ring[k * stride]
            assert v in triangles[h]
            landmark[h] = v
            v = turn[v]

    def expected_step(u, backwards=False):
        dest = (predecessor if backwards else successor)[u // 2]
        return 2 * dest + 1 - u % 2

    runs = {}
    for key, pages in data["cases"].items():
        mode, raw = key.rsplit("/", 1)
        site = int(raw)
        runs[mode, site] = flight(pages, data["roster"], site, triangles)
    enrollment = set()
    for mode, homes, lanes in [
        ("forward", list(landmark), (0, 1)),
        ("empty", flags, (0,)),
        ("backward", flags, (0,)),
        *(
            (f, [flags[v] for v in stars[1]], (0,))
            for f in ("0/1", "11/1", "0/all", "11/all", "all/1")
        ),
    ]:
        enrollment.update((mode, 2 * h + lane) for h in homes for lane in lanes)
    assert set(runs) == enrollment and len(runs) == 94
    matched = 0
    for (mode, u), path in runs.items():
        stride = segment_size[u // 2]
        if mode == "forward":
            assert len(path) >= 10 * stride + 2
            assert path[5 * stride] == u ^ 1 and path[10 * stride] == u
            assert path[10 * stride + 1] != path[1]
            for i in range(10):
                arc = path[i * stride : (i + 1) * stride + 1]
                assert all(expected_step(a) == b for a, b in zip(arc, arc[1:]))
                assert all(h // 2 not in landmark for h in arc[1:-1])
                assert rotate[arc[0] // 2] == arc[-1] // 2 and arc[0] % 2 != arc[-1] % 2
                assert turn[landmark[arc[0] // 2]] == landmark[arc[-1] // 2]
                # The same paid directed contacts occur on a fresh launch with
                # that exact initial register. Local receipt dates can differ.
                assert runs["forward", arc[0]][: stride + 1] == arc
                matched += int(i > 0)
        elif mode == "empty":
            assert path == runs["forward", u][: stride + 1]
        elif mode == "backward":
            assert all(
                expected_step(a, True) == b
                for a, b in zip(path[: 5 * stride], path[1 : 5 * stride + 1])
            )
            assert path[5 * stride] == runs["forward", u][5 * stride] == u ^ 1
            assert path[stride] != runs["forward", u][stride]
    assert matched == 360

    table = {}
    for setting in ("0/1", "11/1", "0/all", "11/all", "all/1"):
        first, final = setting.split("/")
        first_pass = second_pass = 0
        for v in stars[1]:
            u = 2 * flags[v]
            path = runs[setting, u]
            stride = segment_size[u // 2]
            bare = runs["forward", u]
            assert path[: stride + 1] == bare[: stride + 1]
            passed = len(path) > stride + 1
            assert passed == (first == "all" or turn[v] in stars[int(first)])
            first_pass += passed
            if passed:
                assert path[: 2 * stride + 1] == bare[: 2 * stride + 1]
                passed_again = len(path) > 2 * stride + 1
                assert passed_again == (
                    final == "all" or turn[turn[v]] in stars[int(final)]
                )
                second_pass += passed_again
        table[setting] = [first_pass, second_pass]
    assert table == {
        "0/1": [4, 2],
        "11/1": [2, 0],
        "0/all": [4, 4],
        "11/all": [2, 2],
        "all/1": [6, 2],
    }

    # B=11 is fixed by the turn. At both selections the two rigid frames
    # see Bloch cosines -1/sqrt(5) and +1/sqrt(5). Their calibrated mixture
    # gives mean cosine -1/3, with the same squared cosine 1/5.
    p = (1 - 2 * F(1, 3) + F(1, 5)) / 4
    assert p == F(2, 15)
    return {
        "runs": len(runs),
        "calibrationArcs": 40,
        "heldContinuingArcs": matched,
        "paidFirstThenSecondOfSix": table,
        "nonparallelFramePredictionAt11": str(p),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(compare())
