"""Price forecasts from the existing source and door survey, before reading new sales."""
import json
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
JOB = run_path(str(HERE.parent / "forecast.py"))
FACE = (419, 482, 555, 632, 559, 486)
DOSES = (354, 355, 584, 650, 653, 664)


def panels(mesh):
    # Two length-six faces contain each edge. Give the neighbouring face the
    # reverse direction along its common edge so adjacent orientations agree.
    out = [FACE]
    for u, v in pairwise((*FACE, FACE[0])):
        paths = [(v, u)]
        while len(paths[0]) < 6:
            paths = [(*path, int(h)) for path in paths for h in mesh.near[path[-1]]
                     if h not in path and h != mesh.sink]
        adjacent, = [p for p in paths if v in mesh.near[p[-1]] and set(p) != set(FACE)]
        out.append(adjacent)
    return out


def predict(mesh, source, buyer, faces, dose):
    _, stock, hand, _ = JOB["loading"](mesh, source, buyer, dose)
    route = JOB["prediction"](mesh, buyer, stock, hand)
    geometry = [set(pairwise((*face, face[0]))) for face in faces]
    winding = [0] * len(faces)
    cuts = {"opening": winding.copy()}
    receipts = []
    for step, (u, v) in enumerate(pairwise(route), 1):
        for i, edges in enumerate(geometry):
            winding[i] += int((u, v) in edges) - int((v, u) in edges)
        if v == FACE[0]:
            receipts.append([step, u])
            cuts[f"receipt_{len(receipts)}"] = [-3 * x for x in winding]
    cuts["settled"] = [-3 * x for x in winding]
    return {"receipts_at_419": receipts, "transfers": len(route) - 1,
            "catcher": route[-1], "price_changes": cuts}


def load_forecast():
    mesh, source, buyer = JOB["opening"](202)
    faces = panels(mesh)
    return {"faces": faces, "doses": {str(n): predict(mesh, source, buyer, faces, n)
                                      for n in DOSES}}


if __name__ == "__main__":
    # Plain stdout allows publication of this file before native acquisition.
    print(json.dumps(load_forecast(), indent=2))
