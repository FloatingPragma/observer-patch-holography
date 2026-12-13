"""Every strict dyad with a settled empty neighbour on the four deposited spheres."""

from collections import Counter
from functools import cache
import json

import numpy as np
from scipy.linalg import expm

from ....reciprocal_seam.electric import repair_terms, CHARGE_THIRDS as Q
from ....reciprocal_seam.engine import native_inputs
from ...dynamics import Sector
from ...source import MANIFEST, RUNS, digest
from ..free_records.box import cli
from .probe import WAITS

DIGESTS = [
    "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
    "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
    "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135",
    "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6",
]


@cache
def release(left_double, strict_first):
    # 0 is the outer strict endpoint, 1 the shared owner, 2 the quiet vacancy.
    edges = ((0, 1), (1, 2))[:: 1 if strict_first else -1]
    terms = repair_terms(6, 0, 0) if left_double else repair_terms(0, 6, 0)
    sources = {}
    for t in terms:
        order = (t.left, t.right, 0)
        f = tuple(int(t.flux) if a == 0 else 0 for a, b in edges)
        sources.setdefault(t.collar, {})[order] = (f, float(t.amplitude))
    assert (
        len(sources) == 2
        and len(set(tuple(sorted(b.items())) for b in sources.values())) == 1
    )
    by = next(iter(sources.values()))
    y = (5, 4, 0)
    s = Sector(edges, dict(enumerate(y)), by[y][0])
    # Same electric launch on a control with the neutral upper erased.
    absent = Sector(edges, {0: 5, 1: 0, 2: 0}, by[y][0])

    def trials(cell):
        sharp = []
        for w in (y, (4, 5, 0)):
            target = w if cell == s else tuple(i if i != 4 else 0 for i in w)
            j = cell.words.index(target)
            assert cell.fluxes[j] == by[w][0]
            sharp.append(np.eye(len(cell.words))[:, j] * np.sign(by[w][1]))
        a, b = sharp
        z = np.column_stack((a, b, (a + b) / np.sqrt(2))).astype(complex)
        gates = [expm(-1j * cell._generator(m)) for m in cell.layers]
        index = np.array([w.index(5) for w in cell.words])
        out = []
        for n in range(max(WAITS) + 1):
            if n in WAITS:
                u = np.stack(
                    [(abs(z[index == i]) ** 2).sum(axis=0) for i in range(3)], axis=1
                )
                np.testing.assert_allclose(u.sum(axis=1), 1, atol=2e-12, rtol=0)
                out.append(u)
            z = gates[n % 2] @ z
        return np.array(out)

    full = trials(s)
    bare = trials(absent)
    tv = np.sum(abs(full - bare), axis=2) / 2
    return dict(
        left_double=left_double,
        strict_first=strict_first,
        with_upper=full.tolist(),
        erased=bare.tolist(),
        difference_tv=tv.tolist(),
    )


def level(info, mounted):
    n = info["level"]
    path = RUNS / info["archive"]
    assert digest(path) == info["archive_sha256"]
    if mounted:
        mf = MANIFEST.parent.parent / f"level{n}" / "manifest.json"
        assert digest(mf) == DIGESTS[n - 1]
        m = json.loads(mf.read_bytes())
        assert (
            m["release"] == "20261203-electric-seams-v1" and m["seed"] == info["seed"]
        )
        assert (
            m["files"][f"level{n}/" + path.name]["sha256"]
            == digest(mf.parent / path.name)
            == digest(path)
        )
    with np.load(path, allow_pickle=False) as d:
        raw, e, neighbors = d["primary_rows"], d["electric"], d["neighbors"]
        ports, _ = native_inputs(neighbors, d["reverse"], raw)
    depth = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    links = [
        {j: (int(depth[i, k]), int(e[i, k])) for k, j in p} for i, p in enumerate(ports)
    ]
    dyads = set()
    cases = []
    for b in range(len(raw)):
        if raw[b, 2] != 2:
            continue
        a = int(neighbors[b, raw[b, 3]])
        assert neighbors[a, raw[a, 3]] == b and raw[a, 2] == 2
        assert raw[a, 0] + raw[b, 0] == 2 and raw[a, 1] == raw[b, 1] == 1
        dyads.add(tuple(sorted((a, b))))
        rank, f = links[a][b]
        assert links[b][a] == (rank, -f)
        assert f == int(e[a, 6]) - int(e[a, 5])
        assert sorted([int(e[a, 6]), int(e[b, 6])]) == [-3, 0]
        for c, (other, field) in links[b].items():
            if raw[c, 1] != 0:
                continue
            assert field == 0 and links[c][b] == (other, 0) and rank != other
            assert raw[c, 0] == e[c, 6] == 0 and c not in links[a]
            left = bool(raw[a, 0] == 2)
            first = bool(rank < other)
            index = 2 * int(left) + int(first)
            sample = int(e[b, 6] == -3)
            assert Q[6 if left else 0] + f == e[a, 6]
            reading = release(left, first)
            contrast = reading["difference_tv"][-1][sample]
            cases.append(
                dict(
                    owners=[a, b, int(c)],
                    priorities=[rank, other],
                    flux=f,
                    setting=index,
                    sampled_lower=sample,
                    tv37=contrast,
                )
            )
    assert len(dyads) == info["material_summary"]["strict_all_owners"]
    return dict(
        level=n,
        manifest_sha256=DIGESTS[n - 1],
        archive_sha256=digest(path),
        holders=len(raw),
        strict=len(dyads),
        eligible=len({tuple(sorted(c["owners"][:2])) for c in cases}),
        paths=len(cases),
        settings=dict(sorted(Counter(str(c["setting"]) for c in cases).items())),
        cases=cases,
    )


def read(mounted=False):
    m = json.loads((RUNS / "manifest.json").read_text())
    assert m["release"] == "20261203-electric-seams-v1"
    rows = [level(r, mounted) for r in m["runs"] if 1 <= r["level"] <= 4]
    return dict(
        release=m["release"],
        waits=list(WAITS),
        levels=rows,
        predictions=[release(a, b) for a in (False, True) for b in (False, True)],
    )


if __name__ == "__main__":
    cli(read, __file__)
