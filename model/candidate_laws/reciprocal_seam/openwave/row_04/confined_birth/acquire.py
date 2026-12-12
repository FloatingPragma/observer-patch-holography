"""Check the published openings and optional bounded reads on My Passport."""

from ...row_01.catalogue_pairs import measure as origin
from ...row_26.catalogue_source import measure as archive
from ....particles.observer_census.free_material import census
from ....electric import repair_terms
from pathlib import Path
from math import gcd
import json
import numpy as np

HERE = Path(__file__).resolve().parent
FIELD = archive.LDC / "sphere-field.js"


def cases():
    rows, patches, _ = archive.source_data()
    assert rows == origin.inputs() and len(rows) == 1189
    for row, p in zip(rows, patches, strict=True):
        a, b, lam, shared, ka, kb, _, _, edges = row
        assert p["ids"][:2] == [a, b] and p["corners"][:2] == [ka, kb] and p["complete"]
        m = len(edges)
        assert all(i < 2 for i in p["left"][:m]) and all(i >= 2 for i in p["left"][m:])
        assert all(i >= 0 for i in p["right"][:m])
        assert sum(i == 1 for i in p["right"][:m]) == shared
        strict = [i for i, e in enumerate(edges) if e[-1]]
        hits = [i for i in strict if p["right"][i] == 1]
        if not hits:
            continue
        assert len(hits) == 1 and lam == 7
        j = hits[0]
        u = [kb // gcd(ka, kb), -ka // gcd(ka, kb)]
        assert edges[j][7] == u[0] - u[1]
        writes = {}
        for i in strict:
            e = edges[i]
            assert e[:6] == p["taps"][i][:6] and p["taps"][i][-1]
            x, y = map(origin.load, (e[0], e[3]))
            assert {x, y} == {0, 2}
            w = 3 * (x - 1)
            terms = repair_terms(3 * x, 3 * y)
            assert sorted(t.flux for t in terms) == sorted([0, 0, w, w])
            assert all(2 * abs(t.amplitude) == 1 for t in terms)
            assert p["before"][i] == (-3 if x else 0)
            assert p["e"][i] == e[6] == w * (origin.ticket(*origin.orient(e)) == 5)
            writes[i] = w
        yield row, p, j, writes


def mounted(folder=census.DEFAULT):
    assert census.digest(folder / "manifest.json") == origin.MANIFEST
    n = json.loads((folder / "manifest.json").read_bytes())["owners"]
    root = folder / "material"
    h = census.History(root, n)
    fields = np.memmap(root / "electric.i8", mode="r", dtype="i1", shape=(n, 8))
    nread = 0
    for row, p, j, writes in cases():
        for edge in row[8]:
            a, s, k, b, t, remote, flux, _, strict = edge
            i = int(np.searchsorted(h.key, np.uint64(a)))
            assert h.endpoints(i, s) == dict(
                owners=[a, b], slots=[s, t], ports=[k, remote]
            )
            v = int(h.peer[i, s])
            assert h.peer[v, t] == i and h.back[v, t] == s
            assert h.row[i, 0] == origin.load(a) and h.row[v, 0] == origin.load(b)
            assert int(fields[i, s]) == -int(fields[v, t]) == flux
            assert (h.row[i, 4 + s] >> 4) == (h.row[v, 4 + t] >> 4) == strict
            if strict:
                for f, r, g in [(i, s, v), (v, t, i)]:
                    assert h.row[f, 4 + r] == 16 + h.row[f, 0] + 4 * h.row[g, 0]
                    assert int(fields[f, 6]) - int(fields[f, 5]) == int(fields[f, r])
            nread += 1
    return nread


if __name__ == "__main__":
    print(mounted())
