"""Read the first return from local tickets and check the calibrated turn."""

from collections import deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GEOMETRY = run_path(str(HERE / "contours.py"))


def first_return(pages, roster, start, faces):
    words = {int(v): deque(bytes.fromhex(raw)) for v, raw in pages.items()}
    route = [start]
    while words.get(route[-1]):
        payer = route[-1]
        side = words[payer].popleft()
        assert 0 <= side < 3
        receiver = roster[str(payer)][0][side]
        assert receiver % 2 != payer % 2
        slot = words[receiver].popleft() - 3
        assert 0 <= slot < 3 and roster[str(receiver)][1][slot] == payer
        triangle = faces[payer // 2]
        edge = {triangle[side], triangle[(side + 1) % 3]}
        assert edge == set(triangle).intersection(faces[receiver // 2])
        route.append(receiver)
        if receiver // 2 == start // 2:
            break
    return route


def inspect_layout(layout, data, faces, boundary, enclosed):
    measured = {}
    assert len(layout["runs"]) == 12
    for sense in (-1, 1):
        for lane in (0, 1):
            start = 2 * layout["start"] + lane
            for mode in ("flight", "closed", "dark"):
                pages = layout["runs"][f"{sense}/{lane}/{mode}"]
                route = first_return(pages, data["roster"], start, faces)
                if mode == "dark":
                    assert not pages
                    continue
                if mode == "closed":
                    assert len(route) == 2
                    assert sum(len(raw) // 2 for raw in pages.values()) == 2
                    continue
                homes = [u // 2 for u in route]
                assert homes[0] == homes[-1] and len(set(homes)) == len(boundary)
                assert len(homes) == len(boundary) + 1
                assert {frozenset((a, b)) for a, b in zip(homes, homes[1:])} == boundary
                assert route[-1] == 2 * layout["start"] + (lane ^ (enclosed % 2))
                word = bytes.fromhex(pages[str(route[-1])])
                if route[-1] == start:
                    assert word[0] < 3 <= word[1]
                else:
                    assert word[0] >= 3
                assert measured.setdefault(sense, homes[:-1]) == homes[:-1]
    assert measured[-1] == measured[1][:1] + measured[1][:0:-1]
    return measured


def check_turn(inner, outer, level, faces, pole):
    # Determine the actual sense of the 72-degree turn from the narrow guide.
    proper = []
    for turn in GEOMETRY["TURNS"]:
        if turn[pole] == pole:
            tris, action = GEOMETRY["ORBIT"]["refined_rotation"](
                GEOMETRY["FACES"], turn, level
            )
            assert tris == faces
            if all(action[h] == inner[(i + 1) % 5] for i, h in enumerate(inner)):
                proper.append(action)
    assert len(inner) == 5
    (action,) = proper
    stride = len(outer[1]) // 5
    senses = [
        s
        for s, path in outer.items()
        if all(action[h] == path[(i + stride) % len(path)] for i, h in enumerate(path))
    ]
    assert len(senses) == 1 and 5 * stride == len(outer[1])
    assert senses == [[1], [-1], [-1], [1]][level]


def verify():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(archive) == {str(i) for i in range(4)}
    for level_key, data in sorted(archive.items()):
        level = int(level_key)
        faces = GEOMETRY["mesh"](level)
        corners, edges = GEOMETRY["adjacency"](faces)
        layouts = data["layouts"]
        assert set(layouts) == {"inner", "outer", "deformed"}
        assert data["pole"] == 0
        assert layouts["inner"]["start"] == layouts["deformed"]["start"]
        assert layouts["inner"]["inside"] == [data["pole"]]
        (extra,) = set(layouts["deformed"]["inside"]) - {data["pole"]}
        assert extra in corners[data["pole"]]
        assert len(corners[extra]) == (5 if level == 0 else 6)
        measured = {}
        for name, layout in layouts.items():
            inside = set(layout["inside"])
            assert data["pole"] in inside
            enclosed = sum(len(corners[v]) % 2 for v in inside)
            assert (
                enclosed
                == {"inner": 1, "outer": 6, "deformed": 2 if level == 0 else 1}[name]
            )
            internal = sum(a in inside and b in inside for a, b in edges)
            crossings = sum(len(corners[v]) for v in inside) - 2 * internal
            boundary = {
                frozenset(pair)
                for (a, b), pair in edges.items()
                if (a in inside) != (b in inside)
            }
            assert len(boundary) == crossings
            measured[name] = inspect_layout(layout, data, faces, boundary, enclosed)
        check_turn(measured["inner"][1], measured["outer"], level, faces, data["pole"])
        print(
            f"Level {level}: five matched turns; 5 and {len(measured['outer'][1])} contacts. "
            f"Shared-source deformation: {len(measured['deformed'][1])} contacts."
        )
    print("48 completed circuits, 48 stopped releases and 48 dark controls.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
