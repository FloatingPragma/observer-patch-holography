"""Field-independent bearing constraints and explicit null-cut alternatives."""

import json
from itertools import combinations
from pathlib import Path

from flint import arb, ctx

from ......openwave.world import frames
from ....cycle import panel
from ....receivers import stream
from ...join import placement as z

HERE = Path(__file__).resolve().parent
H = HERE.parents[2]
WORLD = HERE.parents[4] / "openwave/world"
BASE = 1597150000
C, A, X, P, Q = 1118, 1113, 1106, 790, 796
W = 1565594275
U = 1565594284
NAMES = tuple(k - BASE if k > BASE else k for k in z.KEYS)
ROOTS = NAMES[:7]
HOMES = NAMES[:7] + NAMES[8:]
CHAIN = ROOTS + (P, Q)
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
FILES = {
    "join": "aab521670b633c0851993095345e3dff55095e0c43461ceff577d13b4730a5be",
    "world": "c639b22bf596a8046ab61a56b7c34ebfe14fda3ba17a9525b5fb297bce0c7023",
    "ports": "c9daebc25d626828ff7e20999db095624fe0dadd1a6c7e724075098b568f2bcc",
    "homes": "7d8e03a6a0dd6a0556557aac1f3b1a983a719239e72ffc95663737d214c3c59c",
    "order": "b62e2b0771646b6194c7f30272915421b31abbff63d58ca6efab4f8e16dbc012",
}


def records():
    doc = panel.read(HERE.parents[1] / "join/proof.json", FILES["join"])
    rec = panel.read(WORLD / "origins.json", FILES["world"])
    ports = panel.read(H / "diamonds/bearings/receipt.json", FILES["ports"])["archive"]
    certificate = panel.read(H / "diamonds/certificate.json", FILES["order"])
    home = panel.read(HERE.parent / "source/homes.json", FILES["homes"])
    assert (
        doc["manifest"]
        == rec["manifest"]
        == home["manifest"]
        == ports["manifest_sha256"]
        == certificate["manifest_sha256"]
        == PIN
    )
    assert rec["joined"] == certificate["joined_sha256"]
    assert (
        tuple(certificate["receivers"])
        == tuple(ports["keys"])
        == stream.PANEL
        == z.KEYS[:7]
    )
    assert tuple(map(tuple, doc["order"]["coordinates"])) == z.ROWS
    homes, views = frames.frames()
    arrivals = {k: homes[k + BASE]["versions"] for k in HOMES if k < 10**6}
    _, dist, _ = stream.inputs()
    for k, counts in zip(ROOTS, dist.tolist(), strict=True):
        if k in arrivals:
            assert arrivals[k] == counts
        arrivals[k] = counts
    far = certificate["source_readings"][0]
    assert far["key"] == z.X
    arrivals[z.X] = far["versions"]
    for i, j in [(C, 0), (A, 3)]:
        assert ports["adjacent"][j] == [BASE + k for k in home["rows"][str(i)]["peer"]]
    p, q = (homes[k + BASE]["ports"] for k in (P, Q))
    assert [p[0], q[0], p[3], q[3]] == [2, 0, 2, 2]
    assert [ports["ports"][i][s] for i in [0, 3] for s in [p[i], q[i]]] == [1, 10, 0, 0]
    chips = {}
    for chart, i, coordinates in views:
        if i in (0, 3):
            a, b = [coordinates[BASE + k] for k in (P, Q)]
            cosine2 = dot(a, b) ** 2 * 4
            if not i:
                assert dot(a, b) > 0 and cosine2 <= 3 * dot(a, a) * dot(b, b)
            chips[f"{chart}/{ROOTS[i]}"] = [
                a,
                b,
                rounded(
                    (arb(dot(a, b)) / arb(dot(a, a) * dot(b, b)).sqrt()).acos()
                    * 180
                    / arb.pi()
                ),
            ]
    return arrivals, home["rows"], chips


def ball(rows, o):
    """Full walks out to two contacts, requiring every interior gateway."""
    reached = {o: 0}
    for t in (1, 2):
        for u, d in list(reached.items()):
            if d != t - 1:
                continue
            row = rows[str(u)]
            for v, k in zip(row["peer"], row["rank"], strict=True):
                if k:
                    reached.setdefault(v, t)
    return reached


def windows(arrivals, rows):
    # Two complete radius-two balls can detect every walk of length <=4.
    near = {k: ball(rows, k) for k in HOMES if k < 10**6}
    dist = {(k, j): arrivals[k][i] for k in HOMES for i, j in enumerate(ROOTS)}
    for s in (P, Q):
        for k in HOMES:
            if k in ROOTS:
                d = dist[s, k]
            else:
                short = [
                    near[k][i] + near[s][i] for i in near[k].keys() & near[s].keys()
                ]
                if short:
                    d = min(short)
                else:
                    # Need an explicit walk of length five.
                    assert any(
                        any(
                            y in near[s] and r
                            for y, r in zip(
                                rows[str(x)]["peer"], rows[str(x)]["rank"], strict=True
                            )
                        )
                        for x in near[k]
                        if str(x) in rows
                    )
                    d = 5
            dist[k, s] = d
    for i in CHAIN:
        for k in CHAIN:
            assert dist[i, k] == dist[k, i]
    assert [
        dist[P, C],
        dist[Q, C],
        dist[P, A],
        dist[Q, A],
        dist[X, A],
        dist[X, C],
        dist[P, X],
        dist[Q, X],
        dist[P, Q],
    ] == [2, 3, 1, 2, 2, 1, 3, 2, 1]
    assert [dist[C, U], dist[A, U], dist[Q, U]] == [3727, 3726, 3728]
    assert [dist[P, W], dist[Q, W]] == [3729, 3730]
    for i, j, v in [(P, Q, -3), (Q, P, 3)]:
        r = rows[str(i)]
        l = r["peer"].index(j)
        assert r["field"][l] == v and r["rank"][l] == 20
    return dist


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def delta(x, y):
    return tuple(x[i] - y[i] for i in range(3))


def norm(v):
    return arb(dot(v, v)).sqrt()


def unit(v):
    m = norm(v)
    return tuple(x / m for x in v)


def rounded(x):
    q = round(float(x), 9)
    assert abs(x - arb(str(q))) < arb("0.000000001")
    return q


def bearing(t, i):
    a, b = (unit(delta(t[k], t[i])) for k in (P, Q))
    theta = dot(a, b).acos()
    cap = 2 * arb.pi() * (1 - (theta / 2).cos())
    return {
        "diameter_deg": rounded(theta * 180 / arb.pi()),
        "smallest_cap_sr": rounded(cap),
    }


def verify(t, dist, D, eps):
    assert len(t) == len({tuple(map(float, p[:3])) for p in t.values()})
    for i, j in combinations(t, 2):
        assert norm(delta(t[i], t[j])) > abs(t[i][3] - t[j][3]) + eps
    for (i, j), n in dist.items():
        if i == j:
            continue
        delay = norm(delta(t[i], t[j])) + t[i][3] - t[j][3]
        assert n * D - D + eps < delay < n * D - eps, (i, j, n, str(delay / D))


def reciprocal(dist):
    out = []
    for fit in json.loads((HERE / "fits.json").read_text()):
        t = dict(zip(HOMES, fit, strict=True))
        verify(t, dist, 10**6, 90)
        chart = {k: tuple(arb(v) / 10**6 for v in h) for k, h in t.items()}
        out.append(
            {
                "C": bearing(t, C),
                "A": bearing(t, A),
                "arrival_796_at_1113": rounded(
                    norm(delta(chart[A], chart[Q])) + chart[Q][3] - chart[A][3]
                ),
                "count2_radius_6_5": aperture(chart, 2, arb(6) / 5),
            }
        )
    # Rational constants in the strict lower-bound proof.
    assert arb(6) * arb.pi() / 180 < arb(105) / 1000
    assert 9 * 500 < 2 * 3726
    assert (4 - (arb(186) / 100) ** 2).sqrt() + (
        arb(14) ** 2 / 10000 + arb(428) / 100 * (arb(105) / 1000) ** 2
    ).sqrt() < arb(998) / 1000
    return out


def alternate(t):
    # Rotate only P about the line from A to C.
    o = t[A]
    v = unit(delta(t[C], o))
    p = delta(t[P], o)
    w = tuple(p[i] - dot(p, v) * v[i] for i in range(3))
    a = 88 * arb.pi() / 180
    z0 = tuple(
        v[(i + 1) % 3] * w[(i + 2) % 3] - v[(i + 2) % 3] * w[(i + 1) % 3]
        for i in range(3)
    )
    return t | {
        P: (
            *(
                o[i] + dot(p, v) * v[i] + a.cos() * w[i] + a.sin() * z0[i]
                for i in range(3)
            ),
            t[P][3],
        )
    }


def aperture(t, m, r):
    """Intersection of the two opening futures with the past cone of A at count m."""

    def radius(i):
        d = norm(delta(t[i], t[A]))
        l = t[A][3] + m - r - t[i][3]
        assert l > 0
        return ((d * d + r * r - l * l) / (2 * r * d)).acos()

    a, b = radius(P), radius(Q)
    theta = dot(*[unit(delta(t[i], t[A])) for i in (P, Q)]).acos()
    if theta > a + b:
        area = arb(0)
    elif theta + b < a:
        area = 2 * arb.pi() * (1 - b.cos())
    else:
        assert abs(a - b) < theta < a + b and a + b < arb.pi()

        def angle(x, y, z):
            return ((x.cos() - y.cos() * z.cos()) / (y.sin() * z.sin())).acos()

        area = 2 * (
            arb.pi()
            - angle(theta, a, b)
            - a.cos() * angle(b, a, theta)
            - b.cos() * angle(a, b, theta)
        )
    return {
        "cap_half_angles_deg": [rounded(x * 180 / arb.pi()) for x in (a, b)],
        "common_solid_angle_sr": rounded(area),
        "flat_transverse_area": rounded(area * r * r),
    }


def seven(arrivals):
    dist = {(i, j): arrivals[i][k] for i in NAMES for k, j in enumerate(ROOTS)}
    original = dict(
        zip(NAMES, [tuple(arb(v) / z.UNIT for v in p) for p in z.ROWS], strict=True)
    )
    moved = alternate(original)
    out = []
    for t in (original, moved):
        verify(t, dist, 1, arb(9) / 10**6)
        for i in (C, A):
            for j in t:
                if i == j:
                    continue
                assert abs(
                    norm(delta(t[i], t[j])) - norm(delta(original[i], original[j]))
                ) < arb("1e-30")
        d = norm(delta(t[P], t[Q])) + t[Q][3] - t[P][3]
        assert d > 1
        out.append(
            {
                "C": bearing(t, C),
                "A": bearing(t, A),
                "arrival_790_at_1106": rounded(
                    norm(delta(t[P], t[X])) + t[P][3] - t[X][3]
                ),
                "reverse_796_at_790": rounded(d),
                "count2_radius_3_4": aperture(t, 2, arb(3) / 4),
                "count3_radius_13_10": aperture(t, 3, arb(13) / 10),
            }
        )
    return out


def run():
    with ctx.workprec(192):
        arrivals, rows, display = records()
        dist = windows(arrivals, rows)
        return {
            "manifest": PIN,
            "hashes": FILES,
            "fits_order": HOMES,
            "world_display": display,
            "receiver_order": ROOTS,
            "790": arrivals[P],
            "796": arrivals[Q],
            "extended_receivers": {
                "windows": len(dist) - len(CHAIN),
                "790": [dist[i, P] for i in HOMES],
                "796": [dist[i, Q] for i in HOMES],
                "witnesses": reciprocal(dist),
            },
            "original_seven": {"windows": 126, "witnesses": seven(arrivals)},
        }


if __name__ == "__main__":
    (HERE / "result.json").write_text(json.dumps(run(), indent=2) + "\n")
