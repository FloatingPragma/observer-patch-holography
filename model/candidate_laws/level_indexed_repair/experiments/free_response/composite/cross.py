"""Launch two simultaneous grants, crossing three signed inputs with two door settings."""

import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE / "exchange.py"))
contacts, stock = lab["contacts"], lab["stock"]
ARCHIVE = HERE / "cross.json.gz"

# Each row runs outwards, from the guide towards the donor. The last two
# donors have the same penultimate contact and differ only in the last door.
ARMS = {
    32676953: (
        (32676928, 32677313, 32677152, 32677159, 32677156, 32674499, 32674520),
        (32674692, 32674717, 32674718, 32674715, 32674708, 32674803, 32674812, 32674815, 32674810),
        (32674692, 32674717, 32674706, 32674711, 32674704, 32674345, 32674408, 32674415, 32674412),
        32674410,
    ),
    32670721: (
        (32670744, 32670733, 32670734, 32670731, 32670820, 32670823, 32670818),
        (32670742, 32670737, 32676872, 32676961, 32676912, 32676919, 32676914, 32676925, 32676900),
        (32670742, 32670737, 32676872, 32676961, 32676966, 32676965, 32676988, 32676979, 32676884),
        32676982,
    ),
    32674381: (
        (33360958, 33360953, 33360940, 33361299, 33361308, 33361311, 33361306),
        (33361016, 33361023, 33361018, 33361013, 33360970, 33360987, 33360990, 33360989, 33360964),
        (33361016, 33361023, 33361020, 33361011, 33360916, 33360923, 33360926, 33360921, 33360908),
        33360898,
    ),
}


def mounts():
    for key, names, original, _, _ in lab["mounts"]():
        d, p, k, v, x, gate, b = [names[i] for i in
                                 (32676953, 32676930, 32674341, 32674355, 32674364, 32674339, 32674360)]
        fixed, zero, plus, minus = ARMS[d]
        paths = (fixed, zero, plus, plus[:-1] + (minus,))
        assert [stock.get(path[-1], 0) for path in paths] == [0, 0, 1, 2]
        assert all(path[-1] % 2 == 0 for path in paths)
        edges = {i: original[i] for i in names.values()}
        side, = set(contacts(p)) - edges.keys()
        spur, = set(contacts(side)) - {p, fixed[0]}
        edges.update({side: p, spur: side, gate: b, x: v, p: k})
        for path, end in zip(paths, (side, gate, gate, gate), strict=True):
            for i, j in zip(path, (end,) + path[:-1], strict=True):
                assert edges.setdefault(i, j) == j
        assert all(lab["study"]["working"](i) and j in contacts(i) for i, j in edges.items())
        yield key, names, edges, paths


def screens(law, edges, width):
    from dataclasses import replace
    import numpy as np

    cover = set(edges)
    for _ in range(width):
        cover.update({j for i in cover for j in contacts(i)})
    mesh = law.native_map(cover)
    ids = {2 * h + lane: 2 * i + lane for i, h in enumerate(mesh.names) for lane in (0, 1)}
    ordered = np.sort(mesh.near, axis=1)
    ordered[ordered == mesh.sink] = -1
    return ids, (replace(mesh, priority=ordered), mesh)


def collect(width):
    echo = runpy.run_path(str(HERE / "echo.py"))
    engine, law = echo["engine"], echo["law"]
    data, rosters = {}, [{}, {}]
    for key, names, edges, paths in mounts():
        b, u, t, d = (names[i] for i in (32674360, 32674367, 32676958, 32676953))
        raw_ids, layouts = screens(law, edges, width)
        for priority, roster in enumerate(rosters):
            screen = layouts[priority]
            cold, ids = engine["opening"](screen, raw_ids, names, edges, {b}, pair=(t, d))
            rows = data[f"{key}/{priority}"] = []
            for prep in (u, b):
                base = echo["grant"](cold, ids, [prep]).advance()
                assert base.settled
                for path in paths[1:]:
                    start = echo["grant"](base, ids, [paths[0][-1], path[-1]])
                    rows.append(echo["ask"](start, ids, names, roster, ()))
    return dict(rosters=rosters, data=data)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    data = collect(4)
    assert len(data["data"]) == 6 and data == collect(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with ARCHIVE.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    print("Three signs and two door settings reproduced on both widths.")
