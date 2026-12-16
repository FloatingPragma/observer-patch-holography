"""Reverse last-exit proof for the extreme Level 202 target. Reads only the frame needed."""

import argparse
import itertools
import json
from collections import deque
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TARGET = 1986912345
AT = 241000616


def run(path):
    root = path / "contacts"
    expected = json.loads((HERE.parents[1] / "collar.json").read_text())
    assert json.loads((root / "layout.json").read_text()) == expected["inputs"]

    def array(filename, dtype, width):
        return np.memmap(root / filename, dtype=dtype, mode="r").reshape(-1, width)

    index = array("index.i32", "<i4", 1).ravel()
    edges = array("neighbors.u32", "<u4", 3)
    electric = array("electric.i8", "i1", 8)
    journal = np.memmap(
        path / "v5-matched.bin",
        dtype=[
            ("name", "<u4"),
            ("c", "<u2"),
            ("b", "<u2"),
            ("lag", "u1"),
            ("mark", "<u2"),
        ],
        mode="r",
    )

    def row(i):
        j = int(index[i])
        assert j >= 0
        return journal[j]

    @lru_cache(maxsize=200000)
    def steps(i):
        good = []
        for slot, q in enumerate(electric[i, :3]):
            if q == -128:
                continue
            j = int(edges[i, slot])
            if j >= len(index):
                raise ValueError("Outside the mounted array")
            t = edges[j].tolist().index(i)
            assert electric[j, t] == -q
            good.append((slot, j))
        return tuple(good)

    @lru_cache(maxsize=100000)
    def ring(i):
        # Local search, with no reference to the receiver versions.
        found = {i}
        front = {i}
        for h in range(6):
            if any(index[q] >= 0 for q in front):
                return h
            front = {j for q in front for _, j in steps(q)} - found
            found.update(front)
        return 6

    def search(width):
        # Starting at the target, do not walk *through* a second member of U.
        queue = deque([(AT,)])
        visited = {AT}
        hit = {}
        while queue:
            path = queue.popleft()
            i = path[-1]
            for _, j in steps(i):
                if j in visited or ring(j) > width:
                    continue
                visited.add(j)
                if index[j] >= 0:
                    hit[j] = path + (j,)
                else:
                    queue.append(path + (j,))
            if len(visited) > 100000:
                raise ValueError("Too wide for this bounded test")
        return hit, len(visited) - 1 - len(hit)

    def report(i, channel):
        raw = row(i)
        t = int(raw["c"])
        if channel:
            t += 1 - (int(raw["lag"]) // 3 ** (channel - 1)) % 3
        return (t, (int(raw["mark"]) >> (2 * channel + 2)) & 3)

    def prefix(y, k):
        # Exhibit a path back to the designated root in U whose first slot wins.
        dist, first = report(y, k)
        todo = [y]
        pred = {y: None}
        while todo:
            i = todo.pop()
            t, s = report(i, k)
            if not t:
                assert row(i)["name"] == expected["receivers"][k]
                break
            for _, j in steps(i):
                if j in pred or index[j] < 0:
                    continue
                if report(j, k) == (t - 1, s) or (
                    t == 1 and report(j, k) == (0, 3) and edges[j, s] == i
                ):
                    pred[j] = i
                    todo.append(j)
        else:
            raise ValueError("No shortest prefix was found in U")
        out = [i]
        while pred[out[-1]] is not None:
            out.append(pred[out[-1]])
        assert len(out) == dist + 1 and edges[i, first] == out[1]
        return out

    assert int(row(AT)["name"]) == TARGET
    panels = []
    last = []
    for width in (0, 4, 5):
        hit, outer = search(width)
        scores = []
        for k in range(4):
            costs = {i: len(chain) - 1 + report(i, k)[0] for i, chain in hit.items()}
            best = min(costs.values())
            true, slot = report(AT, k)
            assert best >= true
            scores.append(best - true)
            if width == 5:
                for y, score in costs.items():
                    if score != true or report(y, k)[1] != slot:
                        continue
                    try:
                        inside = prefix(y, k)
                    except ValueError:
                        continue
                    route = inside + list(reversed(hit[y][:-1]))
                    assert len(route) == true + 1 and route[-1] == AT
                    assert max(ring(i) for i in route) == 5
                    word = bytes(
                        next(s for s, j in steps(a) if j == b)
                        for a, b in itertools.pairwise(route)
                    )
                    assert word[0] == slot
                    last.append(
                        {
                            "root": int(row(inside[0])["name"]),
                            "first": slot,
                            "version": true,
                            "join": int(row(y)["name"]),
                            "prefix": len(inside) - 1,
                            "last_segment": list(word[len(inside) - 1 :]),
                            "heights": [ring(i) for i in route[len(inside) - 1 :]],
                            "all_slots_sha256": sha256(word).hexdigest(),
                        }
                    )
                    break
                else:
                    raise ValueError(
                        "No width-five realizing route with internal prefix"
                    )
        panel = {
            "width": width,
            "exterior": outer,
            "returns": len(hit),
            "minimum_excess": scores,
        }
        if len(hit) == 1:
            y = next(iter(hit))
            panel["only_origin"] = int(row(y)["name"])
            panel["distance"] = len(hit[y]) - 1
            panel["first_versions"] = [report(y, k)[0] for k in range(4)]
        panels.append(panel)
    assert min(panels[1]["minimum_excess"]) > 0
    return {
        "manifest": expected["manifest_sha256"],
        "target": TARGET,
        "panels": panels,
        "routes": last,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", type=Path)
    args = p.parse_args()
    print(json.dumps(run(args.stage), indent=2))
