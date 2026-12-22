"""Offline reconstruction from dyadic address averaging and three-outcome polarimetry."""

import cmath
from fractions import Fraction
import gzip
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
N = 12
BUDGET = 131072
LOG = math.log(2 * BUDGET / 0.01)
STARTS = 2**24


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def cross(a, b):
    return [
        a[(k + 1) % 3] * b[(k + 2) % 3] - a[(k + 2) % 3] * b[(k + 1) % 3]
        for k in range(3)
    ]


def times(s, v):
    return [s * x for x in v]


def minus(u, v):
    return [x - y for x, y in zip(u, v, strict=True)]


def norm(v):
    return math.sqrt(dot(v, v))


def predict_geometry(receipt):
    xyz = receipt["axes"]
    for u in xyz:
        check(abs(norm(u) - 1) < 2e-13, "unit chart")
    edges = [
        (a, b)
        for a in range(N)
        for b in range(a + 1, N)
        if abs(dot(xyz[a], xyz[b]) - 1 / math.sqrt(5)) < 1e-12
    ]
    check(
        edges == [tuple(e) for e in receipt["edges"]] and len(edges) == 30,
        "chart seams",
    )
    z = xyz[0]
    rot = []
    for v in xyz:
        c, s = math.cos(2 * math.pi / 5), math.sin(2 * math.pi / 5)
        h = cross(z, v)
        moved = [c * v[k] + s * h[k] + (1 - c) * dot(z, v) * z[k] for k in range(3)]
        dest = min(range(N), key=lambda p: norm(minus(xyz[p], moved)))
        check(norm(minus(xyz[dest], moved)) < 1e-12, "registered geometric turn")
        rot.append(dest)
    check(rot == receipt["fivefold_permutation"], "registered address action")
    dims = []
    for r in xyz:
        tangent = minus(z, times(dot(r, z), r))
        if norm(tangent) < 1e-10:
            axis = [
                float(k == min(range(3), key=lambda i: abs(r[i]))) for k in range(3)
            ]
            tangent = minus(axis, times(dot(axis, r), r))
        tangent = times(1 / norm(tangent), tangent)
        dims.append([r, tangent, cross(r, tangent)])
    return edges, rot, dims


def sweep(edges, receipt):
    amp = [Fraction(int(i == 0)) for i in range(N)]
    off = {"tag refusal": 1 - receipt["prior_survival"]}
    keep = {}
    recorded = {c["visits"]: c for c in receipt["checkpoint"]}
    for index in range(24):
        word = edges if index < 12 or index % 2 else [(b, a) for a, b in edges[::-1]]
        for step, (a, b) in enumerate(word, start=1):
            k = index * 30 + step
            h = sum(v * v for v in amp)
            local = [amp[i] ** 2 / h for i in (a, b)]
            fail = float((amp[a] - amp[b]) ** 2 / 2)
            for aa in (1, -1):
                for bb in (1, -1):
                    w = 1.0
                    for sign, p in zip((aa, bb), local, strict=True):
                        minus_bit = float(p * (1 - p))
                        w *= 1 - minus_bit if sign == 1 else minus_bit
                    off[f"{k}/{aa},{bb}"] = receipt["prior_survival"] * fail * w
            amp[a] = amp[b] = (amp[a] + amp[b]) / 2
        k = (index + 1) * 30
        if k in recorded:
            h = sum(v * v for v in amp)
            check(
                h == Fraction(recorded[k]["herald"])
                and Fraction(recorded[k]["ever_negative_after_release_bound"])
                == 1 - 1 / (N * h)
                and amp == list(map(Fraction, recorded[k]["amplitudes"])),
                "exact sweep " + str(k),
            )
            keep[k] = (float(h), [float(v) for v in amp])
    off["completed"] = receipt["prior_survival"] * keep[720][0]
    return keep, off


def angular(v, perm, hand, arm):
    power = list(range(N))
    moments = []
    for k in range(10):
        if arm == "which_site":
            a = sum(x * x for i, x in enumerate(v) if power[i] == i)
        else:
            a = sum(x * v[power[i]] for i, x in enumerate(v))
        exponent = -2 * hand - (arm == "half_reference")
        moments.append((a / dot(v, v)) * cmath.exp(1j * math.pi * exponent * k / 5))
        power = [perm[p] for p in power]
    return [
        0.0
        if j % 2 != (arm == "half_reference")
        else sum(
            (moments[k] * cmath.exp(1j * math.pi * j * k / 5)).real / 10
            for k in range(10)
        )
        for j in range(10)
    ]


def sequential(v, perm, hand, label, word):
    h = math.sqrt(dot(v, v))
    init = (
        [[a / h for a in v]]
        if label == "material"
        else [[v[k] / h if k == i else 0.0 for k in range(N)] for i in range(N)]
    )

    def project(vector, m):
        result = [0j] * N
        for t in range(5):
            phase = cmath.exp(2j * math.pi * (m - hand) * t / 5) / 5
            carried = [0j] * N
            for k in range(N):
                result[k] += phase * vector[k]
                carried[perm[k]] = vector[k]
            vector = carried
        return result

    out = []
    retained = []
    for m in range(5):
        mix = [project(vector, m) for vector in init]
        for a, b in word:
            h = sum(abs(x) ** 2 for w in mix for x in w)
            marg = [
                sum(abs(w[k]) ** 2 for w in mix) / h if h > 1.0e-24 else 0.0
                for k in (a, b)
            ]
            lost = sum(abs(w[a] - w[b]) ** 2 for w in mix) / 2
            for aa in (1, -1):
                for bb in (1, -1):
                    weight = 1.0
                    for flag, p in zip((aa, bb), marg, strict=True):
                        q = p * (1 - p)
                        weight *= 1 - q if flag == 1 else q
                    out.append(lost * weight)
            for w in mix:
                w[a] = w[b] = (w[a] + w[b]) / 2
        final = [sum(abs(x) ** 2 for w in mix for x in project(w, j)) for j in range(5)]
        out.extend(final)
        retained.append(final)
    return out, retained


def terminal_laws(source, p, hand, r, z, axis, site):
    if source == "blank":
        p = 0
    if source == "initial":
        p = int(site == 0)
    if source == "dipole":
        p = 1 / N
        magnetic = times(hand / (2 * N), minus(times(3 * dot(r, z), r), z))
    else:
        magnetic = times(hand * p, z)
    # The m=0 orbital eigenvector is the viewing direction.
    c = dot(axis, z)
    zero = (1 - p) * c * c + p * (1 - c * c) / 2
    m = dot(magnetic, axis)
    probs = [(1 - zero + m) / 2, zero, (1 - zero - m) / 2]
    purity = (1 - p) ** 2 + p * p / 2 + dot(magnetic, magnetic) / 2
    recv = []
    for qa in ((1 + purity) / 2, (1 - purity) / 2):
        for qb in (2 / 3, 1 / 3):
            for sign in (1, -1):
                recv.extend(qa * qb * (1 / 3 + t + 2 * sign * t / 3) / 4 for t in probs)
    return probs, recv


def born_table(receipt):
    edges, rot, axes = predict_geometry(receipt)
    keep, negative = sweep(edges, receipt)
    survival = receipt["prior_survival"]
    z = receipt["axes"][0]
    laws = {}
    for arm in ("release", "free", "initial", "dipole", "blank"):
        h, v = keep[720 if arm in ("free", "dipole") else 360]
        groups = [
            1 - survival,
            survival * (1 - keep[360][0]),
            survival * (keep[360][0] - h),
            survival * h,
        ]
        if arm in ("initial", "blank"):
            groups = [1 - survival, 0, 0, survival]
        for hand in (1, -1):
            for site, (r, slots) in enumerate(zip(receipt["axes"], axes, strict=True)):
                p = v[site] ** 2 / h
                for i, axis in enumerate(slots):
                    local, reporter = terminal_laws(arm, p, hand, r, z, axis, site)
                    laws[f"{arm}/{hand}/{site}/{i}/local"] = (groups, local)
                    laws[f"{arm}/{hand}/{site}/{i}/receiver"] = (groups, reporter)
    h, v = keep[720]
    groups = [
        1 - survival,
        survival * (1 - keep[360][0]),
        survival * (keep[360][0] - h),
        survival * h,
    ]
    for hand in (1, -1):
        for arm in ("material", "which_site", "half_reference"):
            p = angular(v, rot, hand, arm)
            ref = receipt["discrete_angular_laws"][f"{hand}/{arm}"]
            check(
                max(abs(x - y) for x, y in zip(p, ref, strict=True)) < 1e-11,
                "angular law",
            )
            laws[f"angle/{hand}/{arm}"] = (groups, p)
    for name, w in (
        ("which_site", v[0] ** 2 + v[1] ** 2),
        ("material", (v[0] - v[1]) ** 2),
    ):
        p = w / (2 * h)
        laws["challenge/" + name] = (groups, [1 - p, p])
    faces = receipt["outward_faces"]
    check(
        len(faces) == len({tuple(sorted(f)) for f in faces}) == 20, "face completeness"
    )
    for idx, (a, b, c) in enumerate(faces):
        check(
            all(tuple(sorted(x)) in edges for x in ((a, b), (b, c), (c, a))),
            "triangular face",
        )
        real = 1 - ((v[a] - v[b]) ** 2 + (v[b] - v[c]) ** 2 + (v[c] - v[a]) ** 2) / (
            2 * h
        )
        for name, x, y in (
            ("material", real, 0),
            ("clockwise", -0.5, -math.sqrt(3) / 2),
            ("reverse", -0.5, math.sqrt(3) / 2),
        ):
            for q, mu in (("X", x), ("Y", y)):
                laws[f"face/{idx}/{name}/{q}"] = (groups, [(1 + mu) / 2, (1 - mu) / 2])
    h, v = keep[360]
    groups = [1 - survival, survival * (1 - h), 0.0, survival * h]
    for hand in (1, -1):
        for name in ("material", "which_site"):
            p, joint = sequential(v, rot, hand, name, [(b, a) for a, b in edges[::-1]])
            check(sum(abs(x) for x in p) > 0, "sequential exposure")
            vals = receipt["same_shell_agreement"][f"{hand}/{name}"]
            for key, value in (
                ("both_expected", joint[hand % 5][hand % 5]),
                ("any_negative", 1 - sum(sum(row) for row in joint)),
                ("readers_equal_and_no_negative", sum(joint[k][k] for k in range(5))),
            ):
                check(abs(vals[key] - value) < 3e-12, "same shell angular record")
            laws[f"sequential/{hand}/{name}"] = (groups, p)
    return laws, negative, axes


def count_check(n, p, k):
    check(type(k) is int and 0 <= k <= n and -5e-13 <= p <= 1 + 5e-13, "invalid bin")
    p = min(1.0, max(0.0, p))
    if p == 0:
        check(k == 0, "forbidden outcome")
    bound = math.sqrt(2 * n * p * (1 - p) * LOG) + 2 * LOG / 3
    check(abs(k - n * p) <= bound, "outside simultaneous count bounds")


def verify(receipt, counts):
    check(
        receipt["tag"] == 1
        and receipt["opportunities"] == [163, 131]
        and abs(receipt["prior_survival"] - 0.999997835029) < 5e-12,
        "charged enrollment",
    )
    laws, negative, axes = born_table(receipt)
    check(
        receipt["seeds"] == [651521, 651533] and receipt["starts"] == STARTS,
        "counter terms",
    )
    expected = {
        f"{s}/{name}" for s in receipt["seeds"] for name in (*laws, "first_negatives")
    }
    check(set(counts) == expected, "all public banks")
    num = 0
    for seed in receipt["seeds"]:
        census = counts[f"{seed}/first_negatives"]
        check(
            set(census) == set(negative) and sum(census.values()) == STARTS,
            "first-negative history",
        )
        for label, p in negative.items():
            count_check(STARTS, p, census[label])
        num += len(census)
        for setting, (groups, probs) in laws.items():
            starts, hits = counts[f"{seed}/{setting}"]
            check(
                sum(starts) == STARTS
                and sum(hits) == starts[-1]
                and abs(sum(probs) - 1) < 1e-10,
                setting + " original starts",
            )
            for p, k in zip(groups, starts, strict=True):
                count_check(STARTS, p, k)
            for p, k in zip(probs, hits, strict=True):
                count_check(starts[-1], p, k)
            num += len(groups) + len(probs)
    check(num + 4000 < BUDGET, "simultaneous coverage")

    def df(k):
        return math.prod(range(k, 0, -2))

    for j in range(2, 13, 2):
        # Rotate the axial product: its overlap is cos(theta)^12. Legendre coefficients give axial spin weights.
        w = Fraction(
            (2 * j + 1) * math.factorial(12) * j * (j + 1),
            df(12 - j) * df(12 + j + 1) * 24,
        )
        check(
            w == Fraction(receipt["symmetric_casimir_weights"][str(j)]),
            "angular band decomposition",
        )
    return axes


def estimates(receipt, counts, axes):
    out = {}
    z = receipt["axes"][0]
    for seed in receipt["seeds"]:
        for arm in ("release", "free", "dipole", "blank", "initial"):
            for meter in ("local", "receiver"):
                coeff = []
                for slot in (0, 1):
                    num = radius = den = 0.0
                    for i, r in enumerate(receipt["axes"]):
                        f = dot(z, axes[i][slot])
                        y = []
                        for hand in (1, -1):
                            _, h = counts[f"{seed}/{arm}/{hand}/{i}/{slot}/{meter}"]
                            y.append((sum(h[::3]) - sum(h[2::3])) / sum(h))
                            radius += abs(f) * math.sqrt(2 * LOG / sum(h)) / 2
                        num += f * (y[0] - y[1]) / 2
                        den += f * f
                    coeff.append((num / den, radius / den))
                out[f"{seed}/{arm}/{meter}"] = coeff
    return out


if __name__ == "__main__":
    receipt = json.loads((HERE / "results.json").read_bytes())
    data = gzip.decompress((HERE / "counts.json.gz").read_bytes())
    check(
        hashlib.sha256(data).hexdigest() == receipt["raw_uncompressed_sha256"],
        "record digest",
    )
    counts = json.loads(data)
    axes = verify(receipt, counts)
    for name, ((r, dr), (t, dt)) in estimates(receipt, counts, axes).items():
        if "/free/" in name or "/dipole/" in name:
            print(f"{name} radial {r:+.6f} ± {dr:.6f}, meridional {t:+.6f} ± {dt:.6f}")
    print("All source, free-sign, surface, transducer, angular and face bins passed.")
