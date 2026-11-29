"""Offline replay of the native source, boundary, clock, shape and ray comparisons."""

import argparse
from collections import defaultdict
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

from interval import Band, shape, volume_normalized
from material import (
    BELT_GAIN,
    POLAR_GAIN,
    REFERENCE,
    arms,
    basis,
    compress,
    distribution,
    geometry,
    group,
    lengths,
    setting,
)

HERE = Path(__file__).resolve().parent
# Simultaneous union bound for individual sign/clock frequencies, word
# entropy linearizations, source spectra and spin-bank means (< 2^20 events).
LOG = math.log(2 * 2**20 / 0.005)


def read(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def h(prob):
    return -math.fsum(q * math.log(q) for q in prob if q)


def quotient(p):
    return [
        x + y for x, y in zip(p[: len(p) // 2], reversed(p[len(p) // 2 :]), strict=True)
    ]


def marginal(p, labels, bins=2048):
    q = [0.0] * bins
    for i, w in zip(labels, p, strict=True):
        q[i] += w
    return q


def observed_entropy(counts, actual):
    n = sum(counts)
    observed = [v / n for v in counts]
    assert min(observed) > 0 and min(actual) > 0
    # H(phat)-H(p)=-sum (phat-p)log p - D(phat||p). The first term
    # uses a bounded reference score. Bound the second by Pearson's
    # chi-square; all cell errors have simultaneous binomial Bernstein bounds.
    lin = math.log(max(actual) / min(actual)) * math.sqrt(LOG / (2 * n))
    chi = 0.0
    for x, p in zip(observed, actual, strict=True):
        w = math.sqrt(2 * p * (1 - p) * LOG / n) + 2 * LOG / (3 * n)
        assert abs(x - p) <= w + 1e-14
        chi += w * w / p
    val = h(observed)
    return Band(val - lin - 1e-12, val + lin + chi + 1e-12)


def odds(count, n):
    r = math.sqrt(LOG / (2 * n))
    return Band(max(0, count / n - r), min(1, count / n + r))


def mesh_check(length, receipt):
    u, v, m = length
    from material import cap_vertices

    points = cap_vertices(u, v, m)
    faces = []
    for i in range(5):
        j = (i + 1) % 5
        faces.extend([(10, i, j), (11, 5 + i, 5 + j), (i, j, 5 + i), (5 + i, 5 + j, j)])
    A = V = 0
    for i, j, k in faces:
        a, b, c = [points[x] for x in (i, j, k)]
        ab = [y - x for x, y in zip(a, b, strict=True)]
        ac = [y - x for x, y in zip(a, c, strict=True)]
        normal = [
            ab[(n + 1) % 3] * ac[(n + 2) % 3] - ab[(n + 2) % 3] * ac[(n + 1) % 3]
            for n in range(3)
        ]
        det = sum(x * y for x, y in zip(normal, a, strict=True))
        for z, point in enumerate(points):
            if z not in (i, j, k):
                assert (
                    det * (sum(x * y for x, y in zip(normal, point, strict=True)) - det)
                    < -1e-8
                )
        A += math.hypot(*normal) / 2
        V += abs(det) / 6
    assert max(abs(x - y) for x, y in zip((A, V), receipt, strict=True)) < 4e-12
    return A, V


def length_and_spectrum(panel, x):
    offers = x["offers"]
    bands = []
    observed = []
    spec = []
    for g in range(3):
        indices = [i for i, e in enumerate(x["edges"]) if group(e) == g]
        n = len(indices) * offers
        likelihoods = []
        lengths_measured = []
        for same in (0, 1):
            count = sum(
                panel["edges"][i]["signs"][same][q] for i in indices for q in (1, 3, 5)
            )
            ticks = sum(panel["edges"][i]["ticks"][same] for i in indices)
            for i in indices:
                signs = panel["edges"][i]["signs"][same]
                assert sum(signs) == offers
            act = odds(count, n)
            assert act.covers([4 / 9, 8 / 27][same]) and odds(ticks, n).covers(0.5)
            likelihoods.append(odds(ticks, n) / act)
            lengths_measured.append(ticks / count)
        same_count = sum(panel["edges"][i]["pair"][j] for i in indices for j in (0, 3))
        pi = odds(same_count, n)
        # Use the same pi in both terms to retain exact dependence.
        q = likelihoods[1] - likelihoods[0]
        bands.append(likelihoods[0] + pi * q)
        observed.append(
            lengths_measured[0]
            + same_count / n * (lengths_measured[1] - lengths_measured[0])
        )
        work = 0
        maxval = 0
        for i in indices:
            r = panel["edges"][i]
            assert sum(r["pair"]) == offers
            for tag, (pair_n, row) in enumerate(
                zip(r["pair"], r["spectrum"], strict=True)
            ):
                vals = x["spectra"][i][tag // 2]
                assert (
                    sum(row) == pair_n
                    and abs(vals[0] + vals[2]) < 1e-10
                    and abs(vals[1]) < 1e-10
                )
                maxval = max(maxval, vals[0] ** 2, vals[2] ** 2)
                work += (row[1] * vals[0] ** 2 + row[3] * vals[2] ** 2) / n
        spec.append(
            Band(
                work - maxval * math.sqrt(LOG / (2 * n)),
                work + maxval * math.sqrt(LOG / (2 * n)),
            )
        )
    return observed, bands, spec


def ordinary_derivatives(features, labels, edges):
    u, v, m = lengths(*REFERENCE[:3])
    A, V = geometry(u, v, m)
    r = m / (2 * math.sin(math.pi / 5))
    b = 5 * r * r * math.sin(2 * math.pi / 5) / 2
    da = [5 * m * side / (2 * math.sqrt(side**2 - m**2 / 4)) for side in (u, v)]
    dv = [b * side / (3 * math.sqrt(side**2 - r**2)) for side in (u, v)]
    da.append((2 * A - da[0] * u - da[1] * v) / m)
    dv.append((3 * V - dv[0] * u - dv[1] * v) / m)
    p = marginal(distribution(REFERENCE, features), labels)
    out = {}
    for arm in ("pole", "belt", "parity", "hidden"):
        u1 = POLAR_GAIN if arm == "pole" else 0
        m1 = BELT_GAIN if arm == "belt" else 0
        v1 = -(dv[0] * u1 + dv[2] * m1) / dv[1]
        coef = (
            u1 / POLAR_GAIN,
            v1 / POLAR_GAIN,
            m1 / BELT_GAIN,
            int(arm == "parity"),
            int(arm == "hidden"),
        )
        dp = marginal(
            [
                sum(c * v for c, v in zip(coef, row, strict=True)) / 4096
                for row in features
            ],
            labels,
        )
        area = da[0] * u1 + da[1] * v1 + da[2] * m1
        ds = -math.fsum(y * math.log(x) for y, x in zip(dp, p, strict=True))
        rel = -math.fsum(
            y * math.log(x) for y, x in zip(quotient(dp), quotient(p), strict=True)
        )
        assert abs(sum(dp)) < 1e-12
        out[arm] = dict(
            area=area, entropy=ds, relative=rel, lower_pole_derivative=v1 / POLAR_GAIN
        )
    return out


def material_test(x):
    edges = [tuple(e) for e in x["edges"]]
    exp = sorted({tuple(e) for e in x["exposed"]})
    visible = x["visible"]
    assert (
        len(edges) == 30
        and len(exp) == 14
        and visible == [z for z in range(12) if z != 4]
    )
    assert set(exp) == {e for e in edges if set(e).intersection(x["gateways"])}
    assert x["branch_matrix_max_error"] < 1e-13
    features = [basis(i, edges, visible) for i in range(4096)]
    labels = [compress(i, visible) for i in range(4096)]
    target = shape(*map(Band, lengths(*REFERENCE[:3])))[1]
    expected = {name: {t for a, t in arms() if name == a} for name, _ in arms()}
    seen = defaultdict(set)
    result = {}
    full_reference = distribution(REFERENCE, features)
    reference = marginal(full_reference, labels)
    measured_ordinary = x["panels"][0]["joint_sector"]
    ordinary_trials = sum(measured_ordinary)
    K = [-math.log(k / ordinary_trials) for k in measured_ordinary]
    # The ordinary score calibration is shared by both held populations.
    # Its uncertainty acts on their joint probability difference.
    calibration_error = max(
        -math.log1p(
            -(
                math.sqrt(2 * p * (1 - p) * LOG / ordinary_trials)
                + 2 * LOG / (3 * ordinary_trials)
            )
            / p
        )
        for p in reference
    )
    held_score_error = (max(K) - min(K)) * math.sqrt(LOG / (2 * x["sector_trials"]))
    for panel in x["panels"]:
        arm, t = panel["arm"], panel["t"]
        coeff = setting(arm, t)
        assert (
            max(abs(i - j) for i, j in zip(panel["setting"], coeff, strict=True))
            < 2e-12
        )
        seen[arm].add(t)
        p = distribution(coeff, features)
        pv = marginal(p, labels)
        qr = quotient(pv)
        true_length = lengths(*coeff[:3])
        mesh = mesh_check(true_length, panel["mesh"])
        measured, bounds, spec = length_and_spectrum(panel, x)
        assert all(z.covers(v) for z, v in zip(bounds, true_length, strict=True))
        raw_a, raw_v = shape(*bounds)
        normal = volume_normalized(bounds, target)
        assert raw_a.covers(mesh[0]) and raw_v.covers(mesh[1])
        if arm != "uniform":
            assert abs(mesh[1] - target.mid()) < 8e-13 and normal.covers(mesh[0])
        counts = panel["joint_sector"]
        trials = sum(counts)
        assert trials == x["sector_trials"]
        gross = observed_entropy(counts, pv)
        relative = observed_entropy(quotient(counts), qr)
        parity = (
            sum(w * (1 - 2 * (u.bit_count() % 2)) for u, w in enumerate(counts))
            / trials
        )
        assert abs(parity - coeff[3]) < 2 * math.sqrt(LOG / (2 * trials))
        assert gross.covers(h(pv)) and relative.covers(h(qr))
        if arm in ("parity", "hidden"):
            assert all(
                abs(
                    (p[u] + p[4095 - u])
                    - (full_reference[u] + full_reference[4095 - u])
                )
                < 1e-14
                for u in range(2048)
            )
            assert (
                max(abs(s - v) for s, v in zip(qr, quotient(reference), strict=True))
                < 1e-14
            )
        if arm == "parity":
            # All ten-tag marginals, hence any statistic using fewer than
            # eleven of the actually exposed tags, are equal at every theta.
            for j in range(11):
                assert all(
                    abs(
                        pv[u]
                        + pv[u ^ (1 << j)]
                        - reference[u]
                        - reference[u ^ (1 << j)]
                    )
                    < 1e-14
                    for u in range(2048)
                )
        if arm == "hidden":
            assert max(abs(s - v) for s, v in zip(pv, reference, strict=True)) < 1e-14
        result[arm, t] = dict(
            measured_area=geometry(*measured)[0],
            area=normal,
            volume=raw_v,
            entropy=gross,
            relative=relative,
            modular=sum(k * w for k, w in zip(K, counts, strict=True)) / trials,
            probabilities=pv,
            measured_entropy=h([k / trials for k in counts]),
            measured_relative=h([k / trials for k in quotient(counts)]),
            spec=spec,
            theta=parity,
            shape=mesh,
            entropy_exact=h(pv),
        )
    assert dict(seen) == expected
    deriv = ordinary_derivatives(features, labels, edges)
    price = -deriv["pole"]["entropy"] / deriv["pole"]["area"]
    price_r = -deriv["pole"]["relative"] / deriv["pole"]["area"]
    print(
        "Ordinary material",
        result["ordinary", 0]["shape"],
        "entropy",
        result["ordinary", 0]["entropy"].pair(),
    )
    print(
        "Ordinary infinitesimal area, full-entropy, relative-entropy responses", deriv
    )
    print("Ordinary prices (full, relative)", price, price_r)
    summaries = {}
    for name in ("pole", "belt", "parity", "hidden"):
        for t in (1 / 64, 1 / 32):
            a = result[name, -t]
            b = result[name, t]
            s = (b["entropy"] - a["entropy"]) / (2 * t)
            rel = (b["relative"] - a["relative"]) / (2 * t)
            area = (b["area"] - a["area"]) / (2 * t)
            work = [
                (u - v) / (2 * t) for u, v in zip(b["spec"], a["spec"], strict=True)
            ]
            resid = s + price * area
            rrel = rel + price_r * area
            dp = [
                (u - v) / (2 * t)
                for u, v in zip(b["probabilities"], a["probabilities"], strict=True)
            ]
            modular = (b["modular"] - a["modular"]) / (2 * t)
            width = held_score_error / t + calibration_error * sum(map(abs, dp))
            modular_band = Band(modular - width, modular + width)
            assert modular_band.covers(
                -math.fsum(v * math.log(p) for v, p in zip(dp, reference, strict=True))
            )
            if name == "pole":
                assert work[0].high < 0 < work[1].low and work[2].covers(0)
            elif name == "belt":
                assert work[0].covers(0) and work[2].high < 0 < work[1].low
            if name in ("pole", "belt"):
                assert s.high < 0 and area.low > 0
            if name == "belt":
                assert resid.high < 0 and rrel.high < 0
            if name == "parity":
                assert (
                    s.high < 0
                    and rel.covers(0)
                    and area.covers(0)
                    and all(i.covers(0) for i in work)
                )
            if name == "hidden":
                assert s.covers(0) and area.covers(0)
            summaries[name, t] = dict(area=area, entropy=s, relative=rel, work=work)
            contrast = dict(
                H=s.pair(),
                A=area.pair(),
                residual=resid.pair(),
                relative_residual=rrel.pair(),
                modular=(b["modular"] - a["modular"]) / (2 * t),
                modular_interval=modular_band.pair(),
            )
            print(name, t, contrast)
    for t in (1 / 64, 1 / 32):
        # Entirely counts based: calibrate one price from first shape, carry
        # its whole interval to the second shape. The analytic comparison above
        # also distinguishes finite secants from the ordinary derivatives.
        s = summaries["pole", t]
        z = summaries["belt", t]
        for which in ("entropy", "relative"):
            observed_price = -s[which] / s["area"]
            residual = z[which] + observed_price * z["area"]
            assert residual.high < 0
            print(
                "Held measured price",
                which,
                t,
                observed_price.pair(),
                "residual",
                residual.pair(),
            )
    print(
        "Local squared-generator responses (upper, lower, belt)",
        {
            a: [k.pair() for k in summaries[a, 1 / 32]["work"]]
            for a in ("pole", "belt", "parity")
        },
    )
    return deriv, price


def observed_tags(d):
    all_reads = 0
    for entry in d["word_reads"]:
        branch = entry["edges"]
        n = len(branch[0]["branch"])
        wrong_relative = wrong_full = 0
        for row in range(n):
            link = {}
            tagged = {}
            for pair, e in zip(branch, d["exposed"], strict=True):
                a, b = e
                left, right = divmod(pair["branch"][row], 2)
                for key, val in ((a, left), (b, right)):
                    assert tagged.get(key, val) == val
                    tagged[key] = val
                obs = pair["active"][row]
                # More frequent activation means opposite retained sectors.
                link[a, b] = int(27 * obs > 10 * entry["exposures_per_seam"])
            relative = {0: 0}
            for _ in range(len(d["visible"])):
                for (i, j), xor in link.items():
                    if i in relative:
                        relative.setdefault(j, relative[i] ^ xor)
                    if j in relative:
                        relative.setdefault(i, relative[j] ^ xor)
            assert sorted(relative) == d["visible"]
            wrong_relative += int(
                any((tagged[i] ^ tagged[0]) != v for i, v in relative.items())
            )
            anchored = {i: v ^ tagged[0] for i, v in relative.items()}
            wrong_full += int(anchored != tagged)
        assert wrong_full == 0 and wrong_relative == 0
        print(
            "Recovered",
            entry["arm"],
            entry["t"],
            n,
            "relative/anchored errors",
            wrong_relative,
            wrong_full,
        )
        all_reads += n
    return all_reads


def flight(d):
    vals = []
    for k, r in enumerate(d["routes"], 1):
        n = r["n"]
        assert sum(r["offers"]) == n == sum(r["ticks"]) and len(r["route"]) == k + 1
        total_off = sum(i * v for i, v in enumerate(r["offers"]))
        total_tick = sum(i * v for i, v in enumerate(r["ticks"]))
        assert total_off == sum(q["offered"] for leg in r["leg_records"] for q in leg)
        assert total_tick == sum(q["ticks"] for leg in r["leg_records"] for q in leg)
        for leg in r["leg_records"]:
            remaining = n
            for z in leg:
                assert remaining == z["offered"] == sum(z["signs"])
                remaining -= sum(z["signs"][i] for i in (1, 3, 5))
            assert remaining == 0
        # On a simple tree with uniform committed tags the equality classes
        # are independent fair bits. Offers are conditionally geometric.
        q = (4 / 9, 8 / 27)
        first = sum(1 / p for p in q) / 2
        second = sum((2 - p) / p**2 for p in q) / 2
        var_tick = (second + first) / 4 - (first / 2) ** 2
        var_off = second - first**2
        # Chebyshev covers all three duration means and three offer means
        # with probability >=0.995 without censoring the geometric tails.
        rate = 0.005 / 6
        err = math.sqrt(k * var_tick / (n * rate))
        err_off = math.sqrt(k * var_off / (n * rate))
        interval = Band(total_tick / n - err, total_tick / n + err)
        assert (
            interval.covers(45 * k / 32) and abs(total_off / n - k * first) <= err_off
        )
        vals.append(interval)
        print(
            "Route",
            r["route"],
            "mean ticks",
            total_tick / n,
            "interval",
            interval.pair(),
            "mean offers",
            total_off / n,
        )
    return vals


def geometry_test(vals, angles):
    def dot(a, b):
        return sum(x * y for x, y in zip(a, b, strict=True)) / (
            math.hypot(*a) * math.hypot(*b)
        )

    cs = [dot(angles[0], angles[i]) for i in (1, 2, 3)]
    assert (
        max(
            abs(a - b)
            for a, b in zip(cs, (1 / math.sqrt(5), -1 / math.sqrt(5), -1), strict=True)
        )
        < 1e-12
    )
    golden = math.sqrt((1 - cs[1]) / (1 - cs[0]))
    r2, r3 = vals[1] / vals[0], vals[2] / vals[0]
    assert r2.low > golden
    xmax = math.pi / (2 * r3.low)
    assert r2.high * xmax < math.pi / 2
    # sin(r*x)/sin(x) is increasing with r here and decreases with x.
    ratio_lower = math.sin(r2.low * xmax) / math.sin(xmax) - 1e-12
    assert ratio_lower > golden
    print(
        "Angular ratios D2/D1, D3/D1",
        r2.pair(),
        r3.pair(),
        "spherical lower bound",
        ratio_lower,
        "required",
        golden,
    )
    return ratio_lower


def source_test(d):
    c = d["source_control"]
    diffs = [0] * len(d["edges"])
    for rows in c["counts"]:
        for k, r in enumerate(rows):
            assert sum(r) == c["n"]
            diffs[k] += sum(
                v
                for z, v in enumerate(r)
                if ((z // 8 in (1, 3, 5)) != (z % 8 in (1, 3, 5)))
            )
            if 0 not in d["edges"][k]:
                assert sum(r[::9]) == c["n"]
    assert all((n > 0) == (0 in e) for n, e in zip(diffs, d["edges"], strict=True))
    print(
        "Source-only changed activations by touching seam",
        [(edge, v) for edge, v in zip(d["edges"], diffs, strict=True) if v],
        "remote",
        sum(v for edge, v in zip(d["edges"], diffs, strict=True) if 0 not in edge),
    )
    return sum(diffs)


def clock_test(hands):
    n = hands["n"]
    ref = {}
    lo, hi, hold = 1.0, 1.0, 0
    for r in hands["series"]:
        assert len(r["counts"]) == 9 and all(
            sum(k) == n and k[3] == 0 for k in r["counts"]
        )
        trace = sum((r["counts"][i][2] - r["counts"][i][0]) / n for i in (0, 4, 8))
        rad = 3 * math.sqrt(2 * LOG / n) + 1e-12
        angle = Band(
            *[math.acos(min(1, max(-1, (trace + t - 1) / 2))) for t in (rad, -rad)]
        )
        assert angle.covers(r["native_angle"])
        if r["s"] > 0:
            if r["edge"] == [0, 1]:
                ref[r["z"]] = angle
            ratio = angle / ref[r["z"]]
            assert ratio.covers(1)
            lo, hi = min(lo, ratio.low), max(hi, ratio.high)
        else:
            assert angle.covers(0)
            hold = max(hold, angle.high)
    print(
        "Native spin-clock active calibrations",
        {z: a.pair() for z, a in ref.items()},
        "all normalized turns",
        [lo, hi],
        "hold upper rad",
        hold,
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--full", action="store_true")
    full = cli.parse_args().full
    receipt = json.loads((HERE / "RECEIPT.json").read_bytes())
    for name, expected_hash in receipt["package_sha256"].items():
        actual = hashlib.sha256((HERE / name).read_bytes()).hexdigest()
        if actual != expected_hash:
            raise ValueError(f"Package checksum failed for {name}")
    if full:
        for name, expected_hash in receipt["primary_rer_sha256"].items():
            actual = hashlib.sha256((HERE.parents[6] / name).read_bytes()).hexdigest()
            if actual != expected_hash:
                raise ValueError(f"Acquisition source checksum failed for {name}")
        for script in (
            "acquire.py",
            "ranging.py",
            "hands.py",
            "equilibrium.py",
            "check_lean.py",
        ):
            subprocess.run(
                [sys.executable, "-B", str(HERE / script)], check=True, cwd=HERE
            )
    x = read("material.json.gz")
    d = read("ranging.json.gz")
    hands = read("hands.json.gz")
    assert (
        x["design"]
        == d["design"]
        == hands["design"]
        == hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    assert (
        hands["clock_design"]
        == hashlib.sha256((HERE / "CLOCK_DESIGN.md").read_bytes()).hexdigest()
    )
    assert x["edges"] == d["edges"] and x["exposed"] == d["exposed"]
    material_test(x)
    assert observed_tags(d) == 4096
    geometry_test(flight(d), x["support_angles"])
    source_test(d)
    clock_test(hands)
    subprocess.run(
        [sys.executable, "-B", str(HERE / "ceiling.py")], check=True, cwd=HERE
    )
    print("OW-26 proper-ball checks passed.")


if __name__ == "__main__":
    main()
