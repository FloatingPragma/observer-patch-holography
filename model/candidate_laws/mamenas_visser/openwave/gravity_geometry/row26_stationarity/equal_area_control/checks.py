"""Standard-library replay of regional geometry, forecasts and held source records."""

import gzip
import hashlib
import json
import math
from pathlib import Path
import sys

from curvature import cross, dot, gradients, parallel_test
from shape import edge_group, material, panels, shape as radical_shape, targets

HERE = Path(__file__).resolve().parent
sys.path.append(str(HERE.parent / "proper_ball"))
from interval import Band, shape as interval_shape  # noqa: E402

LOG = math.log(2 * (2**22) / 0.005)
BETA = 9 / 32


def read(name):
    raw = (HERE / name).read_bytes()
    return json.loads(gzip.decompress(raw) if name.endswith(".gz") else raw)


def digest(name):
    return hashlib.sha256((HERE / name).read_bytes()).hexdigest()


def entropy(p):
    return -math.fsum(v * math.log(v) for v in p if v)


def mean_reduction(x, n):
    return math.sqrt(x * LOG / (2 * n))


def word_interval(counts, truth):
    n = sum(counts)
    freq = [c / n for c in counts]
    errors = [math.sqrt(2 * p * (1 - p) * LOG / n) + 2 * LOG / (3 * n) for p in truth]
    assert all(
        abs(f - p) < e + 1e-15 for f, p, e in zip(freq, truth, errors, strict=True)
    )
    linear = (math.log(max(truth) / min(truth))) * mean_reduction(1, n)
    deficit = math.fsum(e * e / p for e, p in zip(errors, truth, strict=True))
    h = entropy(freq)
    return (
        h,
        Band(h - linear - 2e-12, h + linear + deficit + 2e-12),
        max(e / p for e, p in zip(errors, truth, strict=True)),
    )


def discard(values, i):
    return [
        values[(k & ((1 << i) - 1)) | ((k >> i) << (i + 1))]
        + values[(k & ((1 << i) - 1)) | ((k >> i) << (i + 1)) | (1 << i)]
        for k in range(len(values) // 2)
    ]


def coeff_map(n, edges):
    visible = [i for i in range(12) if n == 12 or i != 4]
    use = [k for k, e in enumerate(edges) if set(e) <= set(visible)]
    masks = [
        (1 << visible.index(edges[k][0])) | (1 << visible.index(edges[k][1]))
        for k in use
    ]
    matrix = [
        tuple(1 - 2 * ((i & m).bit_count() % 2) for m in masks) for i in range(1 << n)
    ]
    return use, masks, matrix


def distribution(weights, matrix, base=None):
    scores = [dot(row, weights) for row in matrix]
    p = (
        [math.exp(s) * v for s, v in zip(scores, base, strict=True)]
        if base is not None
        else [math.exp(s) for s in scores]
    )
    z = math.fsum(p)
    return [v / z for v in p], math.log(z)


def walsh(values):
    x = list(values)
    n = 1
    while n < len(x):
        for i in range(0, len(x), 2 * n):
            for j in range(i, i + n):
                a, b = x[j], x[j + n]
                x[j], x[j + n] = a + b, a - b
        n *= 2
    return x


def solve(a, b):
    m = [list(v) + [r] for v, r in zip(a, b, strict=True)]
    for i in range(len(m)):
        pivot = max(range(i, len(m)), key=lambda j: abs(m[j][i]))
        m[i], m[pivot] = m[pivot], m[i]
        p = m[i][i]
        assert abs(p) > 0.1
        m[i] = [z / p for z in m[i]]
        for j in range(len(m)):
            if i != j:
                t = m[j][i]
                m[j] = [u - t * v for u, v in zip(m[j], m[i], strict=True)]
    return [r[-1] for r in m]


def full_law(n, q, coeff, edges):
    if n == 12:
        return q
    near = sorted({v for e in edges if 4 in e for v in e if v != 4})
    visible = [i for i in range(12) if i != 4]
    X = [[1 - 2 * ((i >> visible.index(j)) & 1) for j in near] for i in range(2048)]
    f = walsh(q)
    cov = [
        [f[(1 << visible.index(i)) ^ (1 << visible.index(j))] for j in near]
        for i in near
    ]
    w = solve(cov, targets(coeff, [(4, i) for i in near]))
    out = [0.0] * 4096
    for i in range(len(q)):
        hidden = dot(X[i], w)
        assert abs(hidden) < 1
        u = (i & 15) | ((i >> 4) << 5)
        out[u] = q[i] * (1 + hidden) / 2
        out[u + 16] = q[i] * (1 - hidden) / 2
    return out


def calibration(ordinary, n, edges, masks, X, f, indices):
    counts = ordinary["reported"] if n == 12 else discard(ordinary["reported"], 4)
    total = sum(counts)
    empirical = [v / total for v in counts]
    q0, z = distribution(ordinary["force"], X)
    pcal, zc = distribution(f["ordinary_inferred_weights"], X)
    assert abs(zc - f["ordinary_log_partition"]) < 2e-12
    mcal = walsh(pcal)
    eps = mean_reduction(4, 2**47)
    exactm = targets(material("ordinary")[1], edges)
    for i, (mask, e, m) in enumerate(zip(masks, edges, exactm, strict=True)):
        p = ordinary["edges"][indices[i]]["pair"]
        mhat = (p[0] + p[3] - p[1] - p[2]) / sum(p)
        assert abs(mhat - mcal[mask]) < 2e-12 and abs(mhat - m) <= eps
    distance = math.dist(ordinary["force"], f["ordinary_inferred_weights"])
    k = len(masks)
    r = 0.0001
    curvature = len(q0) * min(q0) * math.exp(-2 * math.sqrt(k) * r)
    # The covariance Hessian is bounded below because distinct Walsh
    # products have identity uniform Gram matrix, including after centering.
    lam_error = math.sqrt(k) * (eps + 1e-13) / curvature
    assert distance <= lam_error < r
    _, _, relative = word_interval(counts, q0)
    return q0, empirical, relative, lam_error


def profile_bound(q0, qhat, matrix, v_true, v_hat, risk):
    # For every tilt, simultaneously finite calibration cell errors give
    # |Z_hat/Z-1| <= max |error_i|/p_i * E_p |q_tilt/p-1|. Evaluate this
    # at each minimizer to bracket the two profile minima without assuming
    # that the adaptively estimated empirical tilt was fixed beforehand.
    bound = 0
    for v in (v_true, v_hat):
        tilted, z = distribution(v, matrix, q0)
        _, zhat = distribution(v, matrix, qhat)
        delta = risk * sum(abs(u - w) for u, w in zip(q0, tilted, strict=True))
        lim = -math.log1p(-delta) + 1e-12
        assert abs(zhat - z) < lim
        bound = max(bound, lim)
    return bound


def length_bands(r, x):
    pair_trials = x["pair_trials"]
    offers = x["offers"]
    lengths = []
    for k in range(3):
        rows = [
            z for z, e in zip(r["edges"], x["edges"], strict=True) if edge_group(e) == k
        ]
        count = len(rows)
        s = sum(z["pair"][0] + z["pair"][3] for z in rows) / (count * pair_trials)
        width = mean_reduction(1, count * pair_trials)
        agreement = Band(s - width, s + width)
        times = []
        for side in (0, 1):
            for z in rows:
                assert sum(z["pair"]) == pair_trials and sum(z["signs"][side]) == offers
                probs = (1 / 3, 1 / 3, 1 / 3 if side else 1 / 2)
                for j, m in enumerate(z["signs"][side]):
                    p = math.prod(
                        y if j & mask else 1 - y
                        for y, mask in zip(probs, (4, 2, 1), strict=True)
                    )
                    assert abs(m / offers - p) < mean_reduction(1, offers)
            active = sum(
                z["signs"][side][1] + z["signs"][side][3] + z["signs"][side][5]
                for z in rows
            ) / (offers * count)
            tick = sum(z["ticks"][side] for z in rows) / (offers * count)
            r0 = mean_reduction(1, offers * count)
            times.append(Band(tick - r0, tick + r0) / Band(active - r0, active + r0))
        lengths.append(times[0] + agreement * (times[1] - times[0]))
    A, V = interval_shape(*lengths)
    return lengths, A, V


def check_reporter(report, rows, x):
    assert report["path"] == [4, 2, 10]
    nr = x["pair_trials"]
    means = [0.0, 0.0]
    for line in report["lines"]:
        assert line["disabled_mark_count"] == 0
        for z, v in enumerate(line["cases"]):
            assert len(v["probs"]) == 8 and sum(v["counts"]) == nr
            assert all(
                abs(k / nr - p) < mean_reduction(1, nr)
                for k, p in zip(v["counts"], v["probs"], strict=True)
            )
            means[z] += sum(v["counts"][1::2]) / (3 * nr)
    threshold = math.ceil(sum(means) * report["blocks"] / 2)
    assert threshold == report["threshold"]
    nc = report["blocks"]

    def kl(p, q):
        return p * math.log(p / q) + (1 - p) * math.log((1 - p) / (1 - q))

    error = max(
        math.exp(-nc * kl(threshold / nc, means[0] + mean_reduction(1, nr))),
        math.exp(-nc * kl((threshold - 1) / nc, means[1] - mean_reduction(1, nr))),
    )
    assert error < 1e-30
    fixed = [tuple(e) for e in x["edges"] if set(e).intersection((0, 8, 10))]
    used = quiet_errors = 0
    for r in rows:
        hist = r["individual"]
        if hist is None:
            continue
        for j, (u, mark) in enumerate(
            zip(hist["reference_words"], hist["reported_marks"], strict=True)
        ):
            bits = {4: int(mark >= threshold)}
            for (i, k), replies in zip(fixed, hist["gateway_branches"], strict=True):
                pair = replies[j]
                a, b = divmod(pair, 2)
                assert bits.get(i, a) == a and bits.get(k, b) == b
                bits[i], bits[k] = a, b
            assert len(bits) == 12 and sum(v << i for i, v in bits.items()) == u
            quiet_errors += (u >> 4) & 1
            used += 1
    assert used == 18 * 1024 and quiet_errors > used / 3
    return error, used, quiet_errors


def scalar_checks(data, coeff, f, force_error, rootstock):
    length = tuple(map(float, material(*rootstock)[0]))
    _, (dA, dV, dC) = gradients(length)
    measured = f["force_by_length"]
    poly, disc, roots, split = parallel_test(length, measured)
    assert (
        max(
            abs(a - b)
            for a, b in zip(poly, f["scalar_determinant_polynomial"], strict=True)
        )
        < 1e-12
    )
    vectors = [
        cross(dA, dV),
        [2 * y for y in cross(dC, dV)],
        [-y for y in cross(dA, dC)],
    ]
    groupcount = [sum(edge_group(e) == k for e in data) for k in range(3)]
    widths = [
        math.sqrt(sum(count * y * y for count, y in zip(groupcount, vec, strict=True)))
        * force_error
        / BETA
        + 3e-10
        for vec in vectors
    ]
    intervals = [Band(v - r, v + r) for v, r in zip(poly, widths, strict=True)]
    assert all(i.high < 0 for i in intervals) and not roots
    half = length[2] / 2
    v = intervals[0] + half * intervals[1] + half**2 * intervals[2]
    # Chart tangent dU,dD uniquely determined by dA=dV=0 and dM=9/640.
    g = cross(dA, dV)
    tangent = [v * (9 / 640) / g[2] for v in g]
    slope = dot(measured, tangent)
    exactpressure = [
        -sum(p for p, e in zip(coeff, data, strict=True) if edge_group(e) == k) / BETA
        for k in range(3)
    ]
    eslope = dot(exactpressure, tangent)
    width = (
        math.sqrt(sum(nn * y * y for nn, y in zip(groupcount, tangent, strict=True)))
        * force_error
        / BETA
        + 1e-11
    )
    assert abs(slope - eslope) < width and Band(slope - width, slope + width).high < 0
    assert abs(dot(dA, tangent)) < 1e-12 and abs(dot(dV, tangent)) < 1e-12
    print(
        "Ordinary pressure",
        measured,
        "signed parallel polynomial",
        [u.pair() for u in intervals],
        "half-belt determinant",
        v.pair(),
        "curvature conjugate",
        split[2],
        "shear slope",
        [slope - width, slope + width],
    )
    return tangent


def main():
    x = read("ordinary.json.gz")
    held = read("held.json.gz")
    pred = read("forecast.json")
    assert digest("DESIGN.md") == x["protocol"] == held["protocol"] == pred["design"]
    assert pred["ordinary_sha256"] == digest("ordinary.json.gz") and held[
        "forecast_sha256"
    ] == digest("forecast.json")
    rows = x["rows"] + held["rows"]
    assert [(r["name"], r["t"], r["n"]) for r in rows] == [
        (a, t, n) for a, t in panels() for n in (11, 12)
    ]
    assert x["maximum_channel_error"] < 1e-13
    tagerr, used, quiet = check_reporter(x["reporter"], rows, x)
    print(
        "Reporter error bound",
        tagerr,
        "decoded",
        used,
        "passive fixed-tag errors",
        quiet,
    )
    records = {}
    full_laws = {}
    for n in (11, 12):
        org = x["rows"][n - 11]
        f = pred["models"][n - 11]
        use, masks, X = coeff_map(n, x["edges"])
        edges = [x["edges"][j] for j in use]
        q0, emp, rrad, weight_error = calibration(org, n, edges, masks, X, f, use)
        m0 = targets(material("ordinary")[1], edges)
        old = f["forecasts"][0]
        reference_loss = profile_bound(q0, emp, X, [0] * len(edges), old["tilt"], rrad)
        scalar_checks(edges, org["force"], f, weight_error, ("ordinary", 0))
        for r in [rr for rr in rows if rr["n"] == n]:
            name, t = r["name"], r["t"]
            length, coeff = material(name, t)
            target = targets(coeff, edges)
            q, z = distribution(r["force"], X)
            assert abs(z - r["logZ"]) < 1e-12
            spectrum = walsh(q)
            moment_error = (
                max(abs(spectrum[k] - m) for k, m in zip(masks, target, strict=True))
                + 5e-14
            )
            # Walsh correction / Pearson bound on the exact target maximum.
            gap = len(target) * moment_error**2 / (len(q) * min(q))
            assert gap < 1e-23
            physical = full_law(n, q, coeff, x["edges"])
            if n == 12:
                full_laws[name, t] = physical
            passive_success = sum(
                max(physical[i], physical[i + 16]) for i in range(4096) if not i & 16
            )
            assert 0.5 <= passive_success < 0.55
            if name == "ordinary":
                assert abs(passive_success - 0.52) < 1e-12
                print(
                    "Optimal passive ordinary hidden-tag decoding", n, passive_success
                )
            fullpairs = walsh(physical)
            assert all(
                abs(fullpairs[(1 << e[0]) | (1 << e[1])] - p) < 2e-12
                for e, p in zip(x["edges"], targets(coeff, x["edges"]), strict=True)
            )
            assert r["registered"] == r["reported"] and r["relay_errors"] == [0, 0]
            decoded = r["reported"]
            assert sum(decoded) == x["sector_trials"]
            channels = {}
            for hidden, tag in ((4, "original"), (7, "mirrored"), (None, "complete")):
                c = decoded if hidden is None else discard(decoded, hidden)
                pp = physical if hidden is None else discard(physical, hidden)
                est, band, _ = word_interval(c, pp)
                channels[tag] = (est, band, entropy(pp))
            readout = "original" if n == 11 else "complete"
            bands, A, V = length_bands(r, x)
            AA, VV = map(float, radical_shape(length))
            assert A.covers(AA) and V.covers(VV)
            assert (
                max(abs(float(y) - b) for y, b in zip((AA, VV), r["hull"], strict=True))
                < 1e-11
            )
            assert all(b.covers(float(y)) for b, y in zip(bands, length, strict=True))
            h, bi, ideal = channels[readout]
            records[n, name, t] = channels, A, V
            if name == "ordinary":
                baseline = (h, bi, ideal)
                continue
            record = next(
                v for v in f["forecasts"] if v["name"] == name and v["t"] == t
            )
            delta = [v - y for v, y in zip(target, m0, strict=True)]
            modular = -dot(f["ordinary_inferred_weights"], delta)
            tilt, lnZ = distribution(record["tilt"], X, emp)
            assert abs(lnZ - record["tilted_log_normalization"]) < 1e-12
            tilts = walsh(tilt)
            assert all(
                abs(tilts[k] - v) < 2e-12 for k, v in zip(masks, target, strict=True)
            )
            expected = (
                modular
                + lnZ
                - dot(record["tilt"], target)
                - (old["tilted_log_normalization"] - dot(old["tilt"], m0))
            )
            assert (
                abs(expected - record["entropy"]) < 2e-12
                and abs(modular - record["modular"]) < 2e-12
            )
            true_tilt = [u - v for u, v in zip(r["force"], org["force"], strict=True)]
            prediction_error = (
                weight_error * math.hypot(*delta)
                + reference_loss
                + profile_bound(q0, emp, X, true_tilt, record["tilt"], rrad)
                + 5e-12
            )
            actual = ideal - baseline[2]
            assert abs(actual - expected) <= prediction_error
            eq_score = -dot(org["force"], delta)
            kl = math.fsum(p * math.log(p / w) for p, w in zip(q, q0, strict=True))
            assert abs(eq_score - actual - kl) < 2e-12 and kl >= -2e-12
            obs = h - baseline[0]
            band = bi - baseline[1]
            assert band.covers(actual) and abs(
                obs - expected
            ) <= prediction_error + max(obs - band.low, band.high - obs)
            if name == "shear":
                assert abs(obs) > max(abs(obs - band.low), abs(band.high - obs))
            if name in ("shear", "mirror_ordinary", "mirror_shear"):
                assert (
                    max(
                        abs(v - z)
                        for v, z in zip(
                            radical_shape(length),
                            radical_shape(material("ordinary")[0]),
                            strict=True,
                        )
                    )
                    < 1e-62
                )
            print(
                "Held",
                n,
                name,
                t,
                "forecast",
                expected,
                "prediction halfwidth",
                prediction_error,
                "observed",
                obs,
                "99%",
                band.pair(),
                "ordinary work",
                modular,
                "finite deficit",
                kl,
            )
    for n in (11, 12):
        o = records[n, "ordinary", 0][0]
        s = records[n, "shear", 1 / 32][0]
        m = records[n, "mirror_ordinary", 0][0]
        print(
            "Meter on material",
            n,
            [(k, (s[k][1] - o[k][1]).pair()) for k in ("original", "complete")],
        )
        print(
            "Mirror changes",
            n,
            [
                (k, (m[k][1] - o[k][1]).pair())
                for k in ("original", "complete", "mirrored")
            ],
        )
        assert (s["original"][1] - o["original"][1]).low > 0 and (
            s["complete"][1] - o["complete"][1]
        ).high < 0
    # For the complete equilibrium, central inversion permutes all 30
    # equal-group sectors. The mirror's full entropy and two swapped
    # omitted-sensor marginals agree at the model level, beyond counts.
    adjacency = {
        i: {j for e in x["edges"] if i in e for j in e if i != j} for i in range(12)
    }
    inverted = []
    for i, start in adjacency.items():
        twice = start.union(*(adjacency[j] for j in start), {i})
        other = set(adjacency) - twice
        assert len(other) == 1
        inverted.append(other.pop())
    pairs = {tuple(e) for e in x["edges"]}
    assert {tuple(sorted((inverted[a], inverted[b]))) for a, b in pairs} == pairs
    assert inverted[0] == 3 and inverted[4] == 7
    permutation = [
        sum(((word >> i) & 1) << j for i, j in enumerate(inverted))
        for word in range(4096)
    ]
    for name, opposite, t in (
        ("ordinary", "mirror_ordinary", 0),
        ("shear", "mirror_shear", 1 / 32),
    ):
        a = records[12, name, t][0]
        b = records[12, opposite, t][0]
        first, last = full_laws[name, t], full_laws[opposite, t]
        assert (
            max(abs(v - last[j]) for v, j in zip(first, permutation, strict=True))
            < 3e-14
        )
        for left, right in (
            ("complete", "complete"),
            ("original", "mirrored"),
            ("mirrored", "original"),
        ):
            assert abs(a[left][2] - b[right][2]) < 2e-12
    print("Equal-area source, curvature and physical-reporter checks passed.")


if __name__ == "__main__":
    main()
