"""Offline replay of native preparations, independent ticks, entropy, and certified shape maximum."""

from fractions import Fraction as F
from math import fsum, log, sqrt
from pathlib import Path
import argparse
import json
import struct
import sys
import zipfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from certificate import Box, S, atanh, verify  # noqa: E402
from volume import enclosure  # noqa: E402

L = 22
GOOD = (1, 3, 5)


def need(value, text):
    if not value:
        raise ValueError(text)


def rates(i, j, coordinates, rel, t):
    primary = (1 + 2 * t * t) / 3
    if rel:
        compare = 0.0
    elif coordinates[i].index(0) == coordinates[j].index(0):
        compare = primary
    else:
        compare = (1 - t * t) / 3
    p = [(1 - q) / 2 for q in (primary, primary, compare)]
    return [
        float(
            (p[0] if s & 4 else 1 - p[0])
            * (p[1] if s & 2 else 1 - p[1])
            * (p[2] if s & 1 else 1 - p[2])
        )
        for s in range(8)
    ]


def bounded(n):
    # K is at most a geometric waiting time with q>=1/4. Centered
    # absolute moment m is <=2*m!/q^m, giving v=64, b=4.
    return sqrt(2 * 64 * L / n) + 4 * L / n


def hoeff(n):
    return sqrt(L / (2 * n))


def interval(x, rad=0.0):
    q = Box.of(F(str(x)))
    delta = Box.of(F(str(rad)))
    return Box(q.lo - delta.hi, q.hi + delta.hi)


def price(rho, ds, do, cs, co):
    g = (ds - do) / 2
    u = do + g * (1 + rho)
    v = (cs + co) / 2
    a = u / 2
    root = (2 * v * v - 3 * a * a).sqrt()
    b = (a + root) / 2
    s = (4 * v * v - u * u).sqrt()
    au = 3 * (s - u * u / s)
    av = 4 * Box.of(3).sqrt() * v + 12 * u * v / s
    vu = 2 * (a * a + b * b) + (4 * b * b + 8 * a * b) * (1 - 3 * a / root) / 4
    vv = (4 * b * b + 8 * a * b) * v / root
    return 6 * atanh(rho) / (g * (au - av * vu / vv))


def source(bank, n):
    need(sum(map(sum, bank)) == n, "calibration start mismatch")
    reject = sum(bank[s][z] for s in GOOD for z in range(8) if z & 1)
    return (n - reject) / n


def clock(rec, probs):
    n = rec["starts"]
    vis = rec["visits"]
    words = rec["signs"]
    active = sum(probs[i] for i in GOOD)
    need(
        vis == sum(words)
        and n == sum(words[i] for i in GOOD)
        and 0 <= rec["ticks"] <= vis
        and active >= 0.25,
        "missing first booking or tick",
    )
    for i, v in enumerate(words):
        den, pr = (n, active) if i in GOOD else (vis - n, 1 - active)
        need(abs(v / den - probs[i] / pr) <= hoeff(den), "held sign frequency")
    return rec["ticks"] / n


def triangle(a, b, c):
    return sqrt((a + b + c) * (-a + b + c) * (a - b + c) * (a + b - c)) / 4


def area(lens, r, faces, edges):
    lookup = {tuple(e): length for e, length in zip(edges, lens)}
    total = error = 0.0
    for f in faces:
        s = [lookup[tuple(sorted((f[i], f[(i + 1) % 3])))] for i in range(3)]
        total += triangle(*s)
        lo = [length - r for length in s]
        hi = [length + r for length in s]
        minimum = (
            sqrt(
                sum(lo)
                * (-hi[0] + lo[1] + lo[2])
                * (-hi[1] + lo[0] + lo[2])
                * (-hi[2] + lo[0] + lo[1])
            )
            / 4
        )
        for i in range(3):
            a, b, c = i, (i + 1) % 3, (i + 2) % 3
            low = lo[b] ** 2 + lo[c] ** 2 - hi[a] ** 2
            high = hi[b] ** 2 + hi[c] ** 2 - lo[a] ** 2
            error += r * hi[a] * max(abs(low), abs(high)) / (8 * minimum)
    return total, error + 5e-12


def cross(x, y):
    return [
        x[(i + 1) % 3] * y[(i + 2) % 3] - x[(i + 2) % 3] * y[(i + 1) % 3]
        for i in range(3)
    ]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def dist(x, y):
    return sqrt(sum((a - b) ** 2 for a, b in zip(x, y)))


def shape(c, name, step):
    rho = F(2, 71)
    s = F(11, 27)
    q = F(8, 27)
    lo = 1 / (1 - q * q)
    g, h = [lo * x / (2 * (1 - x)) for x in (s, F(8, 27))]
    centers = [lo + g, lo + h]
    u = float(centers[0] + rho * g)
    v = float(centers[1])

    def build(u):
        a = u / 2
        b = (a + sqrt(2 * v * v - 3 * a * a)) / 2
        m = {0: 0, -1: -a, 1: a, -2: -b, 2: b}
        return [[m[x] for x in z] for z in c["coordinates"]]

    def vol(p):
        return fsum(dot(p[i], cross(p[j], p[k])) for i, j, k in c["faces"]) / 6

    ref = build(u)
    p = build(u + float(g) * step)
    if name == "local":
        norm = sqrt(dot(ref[0], ref[0]))
        p[0] = [x + float(g) * step * y / (5 * norm) for x, y in zip(p[0], ref[0])]
    if name == "scale":
        p = ref
        scale = 1 + step / 20
    else:
        scale = (vol(ref) / vol(p)) ** (1 / 3)
    p = [[scale * x for x in row] for row in p]
    lens = [dist(p[i], p[j]) for i, j in c["edges"]]
    delta = [
        (v - float(centers[0 if m else 1])) / float(g if m else h)
        - (float(rho) if m else 0)
        for v, m in zip(lens, c["matched"])
    ]
    return lens, delta, vol(p), p


def read(material, raw, c):
    n = material["clock_starts"]
    w = material["word_starts"]
    coords = c["coordinates"]
    edges = c["edges"]
    mask = c["matched"]
    pol = [[rates(i, j, coords, z, F(1, 3)) for z in (0, 1)] for i, j in edges]
    iso = [rates(*edges[0], coords, z, F(0)) for z in (0, 1)]
    need(
        all(
            abs(a - b) < 1e-14
            for pair1, pair2 in zip(pol, material["native_sign_probabilities"])
            for s1, s2 in zip(pair1, pair2)
            for a, b in zip(s1, s2)
        ),
        "native pair law",
    )
    main = [i for i, v in enumerate(mask) if v]
    passed = 0
    matched = 0
    rejected = [0] * 7
    control_counts = {
        key: [0, 0] for key in ("always_open", "disabled", "reversed_sign")
    }
    for tag, *marks in struct.iter_unpack("<H6B", raw):
        veto = sum(x // 8 in GOOD and bool(x % 8 & 1) for x in marks)
        rejected[veto] += 1
        score = sum(
            1 - 2 * (((tag >> edges[e][0]) ^ (tag >> edges[e][1])) & 1) for e in main
        )
        keep = (
            not any(x & 1 for x in marks),
            True,
            not any(x // 8 in GOOD and not (x & 1) for x in marks),
        )
        for ctl, retained in zip(control_counts.values(), keep):
            if retained:
                ctl[0] += 1
                ctl[1] += score
        if veto:
            continue
        passed += 1
        matched += sum(
            1 - 2 * (((tag >> edges[e][0]) ^ (tag >> edges[e][1])) & 1) for e in main
        )
    nn = sum(rejected)
    need(nn == material["direct_starts"], "unretained source starts")
    truepass = float(((1 - F(8, 27) / 3 + 1 - F(8, 27) / 2) / 2) ** 6)
    need(
        abs(passed / nn - truepass) <= hoeff(nn)
        and abs(matched / (6 * passed) - 2 / 71) <= 2 * hoeff(6 * passed),
        "fair-source conditioning",
    )
    ctrls = {}
    for (key, (take, sums)), (fraction, moment) in zip(
        control_counts.items(),
        (((7 / 12) ** 6, 1 / 7), (1.0, 0.0), ((67 / 81) ** 6, -2 / 67)),
    ):
        mean = sums / (6 * take)
        need(
            abs(take / nn - fraction) <= hoeff(nn)
            and abs(mean - moment) <= 2 * hoeff(6 * take),
            "physical veto change",
        )
        ctrls[key] = {
            "accepted": take,
            "measured_mean_dimer": mean,
            "half_width": 2 * hoeff(6 * take),
            "predicted_mean": moment,
        }
    calibration = material["source_AB_helper_counts"]
    positive = []
    for r, block in enumerate(calibration):
        for i in range(8):
            for j in range(8):
                need(
                    abs(block[i][j] / n - iso[0][i] * iso[r][j]) <= hoeff(n),
                    "source sign table",
                )
        positive.append(source(block, n))
    vals = [
        clock(rec, pol[main[0] if ix < 2 else mask.index(False)][ix % 2])
        for ix, rec in enumerate(material["ordinary_calibration_times"])
    ]

    def calib(e, h):
        eq, ne = [interval(v, e) for v in positive]
        rho = (eq - ne) / (eq + ne)
        return price(rho, *[interval(v, h) for v in vals])

    eta = calib(0, 0)
    eb = calib(hoeff(n), bounded(n))
    true = float(eta.lo / S)
    eta_error = max(true - eb.lo / S, eb.hi / S - true) + 1e-12
    need(
        eb.lo / S < 1.01521258537127 < eb.hi / S, "independent ordinary price estimate"
    )
    features = [
        tuple(1 - 2 * (((tag >> i) ^ (tag >> j)) & 1) for i, j in edges)
        for tag in range(4096)
    ]
    prior = [1 / 4096 for f in features]
    for e in main:
        prior = [v * (1 + 2 / 71 * f[e]) for v, f in zip(prior, features)]
    rows = []
    direct = {
        "accepted": passed,
        "changed_veto_controls": ctrls,
        "veto_count_histogram": rejected,
        "source_accept_rate": passed / nn,
        "simultaneous_acceptance_half_width": hoeff(nn),
        "accepted_mean_dimer": matched / (6 * passed),
        "accepted_mean_dimer_half_width": 2 * hoeff(6 * passed),
    }
    for arm in material["arms"]:
        name, t = arm["name"], arm["step"]
        exact_lens, delta, volume, p = shape(c, name, t)
        need(
            max(
                abs(x - y)
                for row, r in zip(p, arm["independent_prepared_coordinates"])
                for x, y in zip(row, r)
            )
            < 2e-14,
            "source coordinates",
        )
        q = [
            x + fsum(d * f for d, f in zip(delta, v)) / 4096
            for x, v in zip(prior, features)
        ]
        need(
            min(q) > 0
            and abs(fsum(q) - 1) < 1e-13
            and max(abs(a - b) for a, b in zip(q, arm["registered_densities"])) < 1e-15,
            "held source marginal",
        )
        counts = arm["histogram"]
        need(sum(counts) == w, "word acquisition count")
        d = sqrt(3 * L / (w * min(q)))
        need(
            max(abs(h / w - v) / v for h, v in zip(counts, q)) < d,
            "held word frequencies",
        )
        hh = -fsum(h / w * log(h / w) for h in counts)
        ht = -fsum(x * log(x) for x in q)
        he = log(max(q) / min(q)) * hoeff(w) + d * d + 1e-12
        need(abs(hh - ht) <= he, "entropy counting bound")
        lens = []
        re = bounded(n)
        for i, pair in enumerate(arm["edges"]):
            need(sum(r["starts"] for r in pair) == n, "missing elapsed times")
            for rec, pr in zip(pair, pol[i]):
                clock(rec, pr)
            v = sum(rec["ticks"] for rec in pair) / n
            need(abs(v - exact_lens[i]) <= re, "ranging bound")
            lens.append(v)
        a, ae = area(lens, re, c["faces"], edges)
        at, _ = area(exact_lens, 0, c["faces"], edges)
        volume_check = enclosure(c, p, lens, re)
        need(
            volume_check["interval"][0] <= volume <= volume_check["interval"][1]
            and abs(volume_check["estimate"] - arm["high_precision_mesh_estimate"][1])
            < 2e-10,
            "independent volume fit and certified clock error interval",
        )
        need(
            abs(arm["high_precision_mesh_estimate"][0] - a) < 1e-9,
            "independent held areas",
        )
        rows.append(
            {
                "name": name,
                "step": t,
                "S": hh,
                "A": a,
                "V": volume,
                "observed_V": arm["high_precision_mesh_estimate"][1],
                "certified_volume": volume_check,
                "S_error": he,
                "A_error": ae,
                "exact_S": ht,
                "exact_A": at,
            }
        )
    ref = rows[0]
    for row in rows:
        area_delta = row["A"] - ref["A"]
        ent_delta = row["S"] - ref["S"]
        estimate = ent_delta + true * area_delta
        err = (
            row["S_error"]
            + ref["S_error"]
            + abs(area_delta) * eta_error
            + (true + eta_error) * (row["A_error"] + ref["A_error"])
        )
        row.update(
            delta_A=area_delta,
            delta_S=ent_delta,
            delta_S_plus_price_A=estimate,
            simultaneous_interval=[estimate - err, estimate + err],
        )
        if row["name"] in ("split", "local"):
            need(
                estimate + err < 0 and abs(row["V"] - ref["V"]) < 3e-14,
                "held strict maximum",
            )
    return {
        "direct": direct,
        "ordinary_price": true,
        "ordinary_price_interval": eb.decimal(),
        "ordinary_source_conditional_retention": positive,
        "ordinary_ranging_lengths": vals,
        "input_records": len(rows),
        "rows": rows,
        "simultaneous_confidence": 0.99,
        "union_bound": "Fewer than 100000 two-sided tails, each <=2e^-22; the combined error is below 0.01.",
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    c = json.loads((HERE / "cell.json").read_bytes())
    result = verify()
    need(
        json.loads((HERE / "certificate.json").read_bytes()) == result,
        "matrix certificate",
    )
    with zipfile.ZipFile(HERE / "records.zip") as z:
        out = read(json.loads(z.read("banks.json")), z.read("direct.bin"), c)
    p = HERE / "held-results.json"
    if args.write:
        p.write_text(json.dumps(out, sort_keys=True, separators=(",", ":")) + "\n")
    else:
        need(json.loads(p.read_bytes()) == out, "changed held result")
    print(out["direct"], "ordinary price", out["ordinary_price_interval"])
    print(
        "Largest 99% upper limit of eight signed held changes",
        max(
            r["simultaneous_interval"][1]
            for r in out["rows"]
            if r["name"] in ("split", "local")
        ),
    )


if __name__ == "__main__":
    main()
