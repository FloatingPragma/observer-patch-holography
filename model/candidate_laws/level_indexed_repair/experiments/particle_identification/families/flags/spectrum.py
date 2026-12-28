"""Compare the measured turn kernel with the spatial vector in the 60 flags."""

from decimal import Decimal
import gzip
import json
from geometry import HERE, rotations
from read import count_readout


def geometry_and_kernel(level):
    with gzip.open(HERE / f"books-{level}.json.gz", "rt") as stream:
        raw = json.load(stream)
    flags = [(int(v), w) for v, data in raw["stars"].items() for w in data["cycle"]]
    group = rotations()
    reference = min(flags)
    assert (
        len({(g[reference[0]], g[reference[1]]) for g in group})
        == len(set(flags))
        == 60
    )
    assert {g for g in group if (g[reference[0]], g[reference[1]]) == reference} == {
        tuple(range(12))
    }
    stabilizer = [g for g in group if g[reference[0]] == reference[0]]
    assert len(stabilizer) == 5
    assert {g[reference[1]] for g in stabilizer} == {
        w for v, w in flags if v == reference[0]
    }
    maps = {}
    for signs in ("+", "-", "++", "+-", "-+", "--"):
        confirmed = {}
        for v, k in flags:
            star = raw["stars"][str(v)]
            j = star["cycle"].index(k)
            words = raw["cases"][f"{v}/{j}/{signs}/count"]
            winner = count_readout(
                [words[str(2 * h + len(signs) % 2)] for h in star["ring"]]
            )
            confirmed[v, k] = (v, star["cycle"][winner])
        assert len(set(confirmed.values())) == 60
        for g in group:
            for f, y in confirmed.items():
                assert confirmed[g[f[0]], g[f[1]]] == (g[y[0]], g[y[1]])
        maps[signs] = confirmed
    for f in flags:
        assert maps["+-"][f] == maps["-+"][f] == f
        assert maps["++"][f] == maps["+"][maps["+"][f]]
    return maps


def compare():
    a = geometry_and_kernel(201)
    b = geometry_and_kernel(202)
    assert a == b
    residues = (0, 2, 3)
    cyclic = [(residues[(i + 1) % 3] - residues[i]) % 5 for i in range(3)]
    allowed = {
        max(cyclic[i], cyclic[(i + 1) % 3]) / min(cyclic[i], cyclic[(i + 1) % 3])
        for i in range(3)
    }
    assert allowed == {1, 2}
    e, mu, tau = map(Decimal, ("0.51099895000", "105.6583755", "1776.93"))
    ratio = (tau - mu) / (mu - e)
    return dict(
        flags=len(a["++"]),
        rotations=60,
        ordinaryVectorCopies=3,
        twoStepPhaseFifths=residues,
        cyclicGaps=cyclic,
        singleZoneGapRatios=sorted(allowed),
        pdgMassGapRatio=float(ratio),
    )


if __name__ == "__main__":
    import sys

    text = json.dumps(compare(), indent=2) + "\n"
    path = HERE / "spectrum.json"
    if "--write" in sys.argv:
        path.write_text(text)
    else:
        assert path.read_text() == text
    print(text)
