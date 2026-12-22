"""Independent finite group and raw-record challenge to retained material parity."""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
HASH = {
    "counts": "402b8f1abdfc63f4c2afc0f56865a21d469e8b5f33186d29316e9460a0c38fca",
    "purity_counts": "88665441b42ae487bc5e420b6969b881dd8d6a796910daf2c281ce36893292e5",
    "environment_counts": "6ab343271ac6b7f82c8b6f1f274902bc2349b6cea41f77e82c6c85eac3169ec2",
    "formation": "417096da06d82981ba0088e27aa6ad47a8eddbd3fb2ce178bcd9ae26d21053aa",
}


def load(p, k):
    data = (p / f"{k}.json.gz").read_bytes()
    assert hashlib.sha256(data).hexdigest() == HASH[k]
    return json.loads(gzip.decompress(data))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def unit(a):
    return [v / math.sqrt(dot(a, a)) for v in a]


def axes(g):
    return (
        (0, 1, g),
        (1, g, 0),
        (-1, -g, 0),
        (0, -1, -g),
        (1, -g, 0),
        (g, 0, 1),
        (-g, 0, -1),
        (-1, g, 0),
        (0, 1, -g),
        (g, 0, -1),
        (-g, 0, 1),
        (0, -1, g),
    )


def frame(s, a, b):
    u = unit(s[a])
    v = unit([x - dot(u, s[b]) * y for x, y in zip(s[b], u)])
    return u, v, cross(u, v)


def carry(vector, fr, to):
    coeff = [dot(vector, v) for v in fr]
    return [sum(c * v[j] for c, v in zip(coeff, to)) for j in range(3)]


def geometry():
    phi = (1 + math.sqrt(5)) / 2
    charts = (axes(phi), axes(1 - phi))
    edges = [
        (a, b)
        for a in range(12)
        for b in range(a + 1, 12)
        if abs(math.dist(charts[0][a], charts[0][b]) - 2) < 1e-12
    ]
    group = []
    for a, b in [v for edge in edges for v in (edge, edge[::-1])]:
        row = [(frame(chart, 0, 1), frame(chart, a, b)) for chart in charts]
        t = sum(carry([int(i == j) for j in range(3)], *row[0])[i] for i in range(3))
        character = round(t * t - t - 1)
        group.append((*row, character))
    assert len(group) == 60 and sum(record[2] ** 2 for record in group) == 60
    return charts, edges, group


def turn(v, chart, edge):
    a, b = map(chart.__getitem__, edge)
    r = [
        -math.pi / 5 * (math.sqrt(2) * (x + y) / 4 + z / 4)
        for x, y, z in zip(a, b, cross(a, b))
    ]
    t = math.sqrt(dot(r, r))
    if t == 0:
        return v
    axis = unit(r)
    return [
        math.cos(t) * x + math.sin(t) * y + (1 - math.cos(t)) * dot(axis, v) * z
        for x, y, z in zip(v, cross(axis, v), axis)
    ]


def expected(formation, charts, edges, group):
    selected = {}
    for level, reg in formation["levels"].items():
        for c in reg["cells"]:
            raw = {k: bytes.fromhex(v) for k, v in c["cell_bytes_hex"].items()}
            word = int.from_bytes(raw["internal"][:2], "little") & 4095
            if word.bit_count() == 1:
                ports = [word.bit_length() - 1]
            elif level == "13" and c["cell"] == 0:
                ports = [1, 2, 4, 10]
            else:
                continue
            words = [[] for _ in range(12)]
            for sweep in range(2):
                signs = int.from_bytes(
                    raw["internal"][2:6] if sweep == 0 else raw["internal2"][:4],
                    "little",
                )
                for i in range(30) if sweep == 0 else reversed(range(30)):
                    if signs >> i & 1:
                        a, b = edges[i]
                        words[a].append((a, b))
                        words[b].append((a, b))
                for i, peer in enumerate(c["peers"]):
                    a, b = peer["port"], peer["peer_port"]
                    labels = (a, b) if c["cell"] < peer["peer_cell"] else (b, a)
                    bits = raw["external" if sweep == 0 else "external2"][i]
                    words[a].extend(labels for bit in range(4) if bits >> bit & 1)
            for p in ports:
                q = min(
                    b if p == a else a
                    for a, b in edges
                    if p in (a, b) and not word & (1 << (b if a == p else a))
                )
                edge = tuple(sorted((p, q)))
                stocks = []
                for site, chart in ((p, charts[1]), (q, charts[0])):
                    v = [1.0, 0.0, 0.0]
                    for e in words[site] + [edge]:
                        v = turn(v, chart, e)
                    stocks.append(v)
                u, v = stocks
                prob = (
                    5
                    / 60
                    * sum(
                        chi * dot(u, carry(u, *marked)) * dot(v, carry(v, *clear))
                        for clear, marked, chi in group
                    )
                )
                selected[f"{level}/{c['cell']}/{p}"] = prob
    assert len(selected) == 22
    return selected


def margin(n, extent=1):
    return extent * math.sqrt(math.log(2 * 262144 / 0.01) / (2 * n))


def active(h):
    # Return conditional rates in retained pointer bins on complete optical
    # enrollments; every deadline in either observer remains counted separately.
    counts = [0, 0, 0]
    double = [0, 0, 0]
    deadlines = 0
    for ix, k in enumerate(h):
        flag, pointer = divmod(ix // 81, 3)
        z = ix % 81
        a, b, c, d = (z // 27, z // 9 % 3, z // 3 % 3, z % 3)
        if a != 2 and c != 2 and a != c or b != 2 and d != 2 and b != d:
            assert k == 0
        if 2 in (a, b, c, d):
            deadlines += k
        elif flag:
            counts[pointer] += k
            if (a, b) == (1, 1):
                double[pointer] += k
    return counts, double, deadlines


def audit(root):
    folder = root / "row_04/retained_parity"
    formation = load(root / "row_04/sphere_coincidence", "formation")
    parity = load(folder, "counts")
    purity = load(folder, "purity_counts")
    environment = load(folder, "environment_counts")
    model = expected(formation, *geometry())
    low = []
    boundary = []
    clean = disagree = auxfive = auxthree = 0
    worst = 0.0
    share = 0
    deadlines = 0
    for source, struct in parity["subjects"].items():
        theory = model.get(source, 5 / 9)
        for lab in range(2):
            for service in ("native", "common", "seam", "environment"):
                for method in (
                    "retained",
                    "separate",
                    "record_address",
                    "erase_read",
                    "erase_correct",
                ):
                    raw = struct["banks"][service + "/" + method]["draws"][lab]
                    assert len(raw) == 486 and sum(raw) == parity["starts"]
                    n, k, cut = active(raw)
                    deadlines += cut
                    if service == "native" or (
                        service == "common" and method in ("retained", "erase_correct")
                    ):
                        assert sum(k) == 0
                    if service == "environment" and method == "retained":
                        assert sum(n) == sum(k)
                    if service == "common" and method in (
                        "erase_read",
                        "separate",
                        "record_address",
                    ):
                        assert abs(sum(k) / sum(n) - theory / 2) <= margin(sum(n))
                    if (service, method) == ("common", "erase_read"):
                        assert k[0] == 0 and n[2] == 0
                        assert abs(k[1] / n[1] - theory) <= margin(n[1])
                        if source in model:
                            worst = max(worst, abs(k[1] / n[1] - theory))
                            low.append(k[1] / n[1])
                            share += n[1]
                    if source in model and (service, method) == ("seam", "retained"):
                        boundary.append(sum(k) / sum(n))
        if source not in model:
            continue
        for service in ("seam", "seam_scrambled", "environment", "native"):
            for raw in purity["sources"][source][service]["draws"]:
                assert sum(raw) == purity["starts"] and len(raw) == 68
                n = sum(raw[64:])
                mismatch = raw[65] + raw[66]
                if service == "native":
                    assert n == 0
                elif service == "seam":
                    assert mismatch == 0
                    clean += n
                else:
                    assert abs(mismatch / n - 1 / 3) <= margin(n)
                    disagree += mismatch
        for arm in ("three", "five", "native"):
            for raw in environment["sources"][source][arm]:
                assert len(raw) == 32 and sum(raw) == environment["starts"]
                for i, k in enumerate(raw):
                    sign, sector, anti, scalar = (
                        i // 16,
                        i // 4 % 4,
                        i // 2 % 2,
                        i % 2,
                    )
                    if scalar and anti:
                        assert k == 0
                    if sign and arm == "native" and k:
                        assert sector in (1, 2) and (anti, scalar) == (0, 1)
                    elif sign and arm != "native" and k:
                        assert (
                            sector == 3 and scalar == 0 and anti == int(arm == "three")
                        )
                        if arm == "three":
                            auxthree += k
                        else:
                            auxfive += k
    print(
        "proper-scalar, exchange-odd model range",
        min(model.values()),
        max(model.values()),
        "observed minus-pointer branch",
        min(low),
        max(low),
        "max error",
        worst,
        "complete events",
        share,
    )
    print(
        "all optical deadlines",
        deadlines,
        "retained seam-specific leakage",
        min(boundary),
        max(boundary),
    )
    print(
        "coherent seam double enrollments",
        clean,
        "tracial two-copy mismatches incl reset",
        disagree,
    )
    print(
        "positive apparatus SWAP, nonscalar five",
        auxfive,
        "negative nonscalar three",
        auxthree,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("openwave", nargs="?", type=Path, default=ROOT)
    audit(ap.parse_args().openwave)
