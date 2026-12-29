"""Read the single-mobile journals and check the dimensionless circular-tracer test."""

from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def trace(books, rosters, start):
    """One released surplus moves to the payee. Consume both endpoint journals in order."""
    words = {int(h): bytes.fromhex(w) for h, w in books.items()}
    used = Counter()
    path = []
    u = start
    while used[u] < len(words.get(u, b"")):
        issue = words[u][used[u]]
        used[u] += 1
        assert (issue & 7) < 3
        v = rosters[str(u)]["doors"][issue & 7]
        receipt = None
        if v in words:
            assert used[v] < len(words[v])
            receipt = words[v][used[v]]
            used[v] += 1
            assert (receipt & 7) in (3, 4, 5)
            assert rosters[str(v)]["incoming"][(receipt & 7) - 3] == u
            assert (issue >> 3) == (receipt >> 3)
        path.append((u, issue, v, receipt))
        u = v
    assert all(used[h] == len(w) for h, w in words.items())
    return path


def paid_control():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert data["plan"] == sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
    assert set(data["samples"]) == {f"{i}/{d}" for i in range(12) for d in (-1, 1)}
    returns = Counter()
    for key, row in data["samples"].items():
        sense = int(key.split("/")[1])
        p = [2 * row["ring"][(sense * j) % 5] + (j % 2) for j in range(12)]
        rosters, trial = row["rosters"], row["trials"]
        assert not trial["reference-blank"] and not trial["turned-blank"]
        straight, turned = [
            trace(trial[h], rosters, p[0]) for h in ("reference", "turned")
        ]
        assert len(straight) >= 11 and len(turned) >= 5
        assert straight[:4] == turned[:4]
        assert [s[2] for s in straight[:10]] == p[1:11] and straight[10][2] != p[11]
        assert [s[2] for s in turned[:4]] == p[1:5] and turned[4][2] == p[3]
        assert straight[4][0] == turned[4][0] == p[4] and straight[4][2] == p[5]
        assert straight[4][3] is not None and turned[4][3] is not None
        indices = tuple(
            tuple(i for i, ticket in enumerate(path, 1) if ticket[2] == p[0])
            for path in (straight, turned)
        )
        returns[indices] += 1
    assert returns == {((10,), ()): 12, ((10, 20), (8, 10)): 12}
    print(
        "24 matched launches, all first four bilateral tickets identical; forward prefix 10 versus 4."
    )
    print(
        "Return transfer numbers (reference, turned):",
        dict(sorted(returns.items())),
    )


def observe(z, k, y):
    """All inputs dimensionless. z=β², k=(1−B)², y=(beats per radian)²."""
    assert 0 < z < 1 and k > 0 and y > 0
    f = k / (1 - z) ** 2
    radius2 = y * z / (1 - z)
    strength2 = radius2 * f**2 * z**2
    return f, radius2, strength2


def controls():
    records = []
    for r in (8, 11, 17):
        z = F(1, r - 2)
        k = (1 - z) ** 2 / (1 + 2 * z)
        y = (1 - z) * r * r / z
        f, radius2, h2 = observe(z, k, y)
        assert f == 1 - F(2, r) and radius2 == r * r and h2 == 1
        # A radial guide supplies the same measured local speed and central
        # beats per radian when C and N at the station are unchanged.
        n2 = 1 - F(2, r)
        omega2 = n2 * z / (r * r)
        assert r * r * omega2 / n2 == z and n2 * (1 - z) / omega2 == y
        # In the modified metric N'/N vanishes here. Then dr/dℓ = C'
        # and free release from rest has zero areal acceleration.
        assert k != f
        records.append((z, k, y))
    print(
        "Synthetic vacuum: inferred squared radii 64, 121, 289; squared strength 1, 1, 1."
    )

    # A matched circular guide can supply the same local angular speed in a
    # metric with the same null geometry and shell lapses but zero lapse gradient.
    print(
        "Matched guided reconstruction: f =",
        [str(k) for _, k, _ in records],
        "; inward release acceleration zero at every sampled shell.",
    )

    # This held synthetic station passes the local orbit/bearing relation but
    # its mass length differs from that read at the preceding two stations.
    z, k, y = records[-1]
    assert (1 + 2 * z) * k == (1 - z) ** 2 and observe(z, k, 4 * y)[2] == 4
    print(
        "Held changed scale: squared strength 4; common inverse-square reading rejected."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to audit all native books.")
    paid_control()
    controls()
