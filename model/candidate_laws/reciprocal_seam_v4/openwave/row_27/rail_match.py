"""Three field writes at eleven homes. Only re-extraction needs the full files."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

OUT = Path(__file__).with_suffix(".json")
FACES = OUT.with_name("eleven_faces.json")
NAMES = "GABCDEHJKLF"
CHART = "63b2253c1f1c95d4955d876589801bb5530983976b4cd441b6259bb0e9f0bbad"
PRODUCTS = "400fbd971222fbf9590679d6e244e4067a37d68bfb78018dffe97f34edb5d7ef"


def opposite(rows, tap):
    """Follow the opposite tap dart around a simple, unmerged six-sided face."""
    x, y = tap[::-1]
    edges = []
    for _ in range(6):
        edges.append((x, y))
        row = rows[y]
        x, y = y, row[(row.index(x) + 1) % 3]
    assert (x, y) == tuple(tap[::-1]) and len(set(edges)) == 6
    return edges


def next_faces(rows, index, tap):
    """Trace unlisted neighbours of the opposite face, including merged cells."""
    seen = set()
    for i, j in opposite(rows, tap):
        if (j, rows[j].index(i)) in index or (j, i) in seen:
            continue
        todo, darts, boundary = [(j, i)], set(), set()
        while todo:
            x, y = todo.pop()
            if (x, y) in darts:
                continue
            darts.add((x, y))
            row = rows[y]
            k = row.index(x if x in row else -x)
            todo.append((y, abs(row[(k + 1) % 3])))
            if x not in row:
                todo.append((y, x))
            elif (y, x) in boundary:
                boundary.remove((y, x))
            else:
                boundary.add((x, y))
        assert len(darts) % 6 == 0
        seen.update(darts)
        yield darts, boundary


def indices(faces):
    return {tuple(d): j for j, f in enumerate(faces["apertures"]) for d in f}


def extract(directory, faces):
    raw = (directory / "rail_signals.json").read_bytes()
    chart = (directory / "strand_chart.json").read_bytes()
    rail = json.loads(raw)
    assert sha256(raw).hexdigest() == faces["rail_sha256"]
    assert sha256(chart).hexdigest() == rail["chart"] == CHART
    assert rail["manifest_sha256"] == faces["runs"][rail["run"]]
    assert rail["guide"] == [faces["homes"][k] for k in NAMES]
    products = (directory / "rail_products.json").read_bytes()
    assert sha256(products).hexdigest() == PRODUCTS
    product = json.loads(products)
    assert product["signals_sha256"] == faces["rail_sha256"]
    assert product["gains"] == [162, 1458]
    assert product["powers"][:5] == [[0, 0], [1, 0], [0, 1], [2, 0], [1, 1]]
    table = {i: row for i, *row in json.loads(chart)["cases"]["second"]["rows"]}
    rows = {i: row[:3] for i, row in table.items()}
    owners = set(rail["guide"])
    panels = {}
    for name, panel in rail["panels"].items():
        owners.update(i for i, _ in opposite(rows, panel["tap"]))
        for darts, _ in next_faces(rows, indices(faces), panel["tap"]):
            owners.update(x for pair in darts for x in pair)
        observed = product["panels"][name]
        assert observed["tap"] == panel["tap"]
        panels[name] = dict(
            tap=panel["tap"],
            pilot=panel["pilot"],
            held=panel["held"],
            stop4=observed["sums"][4][:5],
        )
    return dict(
        rail_sha256=faces["rail_sha256"],
        chart_sha256=CHART,
        product_sha256=PRODUCTS,
        denominator=rail["den"],
        edges=rail["edges"],
        panels=panels,
        local_rows=[[i, *table[i]] for i in sorted(owners)],
    )


def forecast(faces, data):
    table = {i: row for i, *row in data["local_rows"]}
    rows = {i: row[:3] for i, row in table.items()}
    guide = [faces["homes"][k] for k in NAMES]
    index = indices(faces)
    area = np.array(faces["areas"])
    eye = np.eye(len(area))

    def dart(u, v):
        return u, rows[u].index(v)

    def seam(u, v):
        return eye[index[dart(u, v)]] - eye[index[dart(v, u)]]

    edges = []
    paths = np.zeros((11, 10))
    for h, (i, j, p, q, _) in enumerate(data["edges"]):
        u, v = guide[i], guide[j]
        assert [table[x][3 + rows[x].index(y)] for x, y in [(u, v), (v, u)]] == [p, q]
        edges.append(seam(u, v))
        paths[j] = paths[i]
        paths[j, h] -= 1
    # Measured blocks, including the full U_2. Only the missing
    # column requires continuation via the boundary of the opposite face.
    edges = np.array(edges)
    U = np.array(faces["first_four"][:3])
    for name, panel in data["panels"].items():
        u, v = panel["tap"]
        assert dart(v, u) not in index
        tap = index[dart(u, v)]
        partial = -(edges / np.sqrt(area)) @ U[:, :, tap].T / (9 * np.sqrt(area[tap]))
        partial = partial.T
        counts = np.zeros(len(area))
        for x, y in opposite(rows, [u, v]):
            d = dart(y, x)
            if d in index:
                counts[index[d]] += 1
        for _, boundary in next_faces(rows, index, panel["tap"]):
            for x, y in boundary:
                d = dart(y, x)
                if d in index:
                    assert not edges[:, index[d]].any()
        h = counts / (9 * np.sqrt(area))
        pilot = partial.copy()
        pilot[1] += (edges / np.sqrt(area)) @ h / 9
        pilot[2] += (edges / np.sqrt(area)) @ (U[1] @ h + (4 / 3) * h) / 9
        held = paths @ pilot.cumsum(axis=0).T
        yield name, tap, partial, pilot, held


def verify(faces, data):
    assert data["rail_sha256"] == faces["rail_sha256"] and data["chart_sha256"] == CHART
    assert data["product_sha256"] == PRODUCTS
    for name, tap, partial, pilot, held in forecast(faces, data):
        scale = data["denominator"]
        for key, predicted in [("pilot", pilot), ("held", held)]:
            assert np.max(abs(predicted * scale - data["panels"][name][key])) < 0.5
        X, Y = np.rint(held[:, 1:] * [162, 1458]).astype(int).T
        dx, dy = X[:, None] - X, Y[:, None] - Y
        assert np.all(dx * dy >= 7 * dx**2)
        n, x, y, xx, xy = data["panels"][name]["stop4"]
        assert n == 2**26 and n * xy - x * y >= 7 * (n * xx - x * x) > 0
        print(
            name,
            "face",
            tap,
            "all bins agree, largest write-two omission",
            round(float(max(abs(pilot[1] - partial[1]))), 9),
            "stop-four slope",
            round((n * xy - x * y) / (n * xx - x * x), 8),
        )


if __name__ == "__main__":
    survey = json.loads(FACES.read_text())
    if len(sys.argv) > 1:
        result = extract(Path(sys.argv[1]), survey)
        if OUT.exists():
            assert result == json.loads(OUT.read_text())
        else:
            OUT.write_text(json.dumps(result, indent=1) + "\n")
    verify(survey, json.loads(OUT.read_text()))
