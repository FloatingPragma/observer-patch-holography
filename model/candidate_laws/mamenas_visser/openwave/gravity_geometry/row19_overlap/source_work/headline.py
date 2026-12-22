"""Independent standard-library reduction of both ordinary heat and the separate collar score."""

import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def receipt(name):
    return json.loads((HERE / name).read_bytes())


def transpose(a):
    return list(zip(*a))


def prod(a, b):
    return [[sum(i * j for i, j in zip(r, c)) for c in transpose(b)] for r in a]


def inverse(a):
    m = [list(row) + [float(i == j) for j in range(3)] for i, row in enumerate(a)]
    for i in range(3):
        k = max(range(i, 3), key=lambda j: abs(m[j][i]))
        m[i], m[k] = m[k], m[i]
        scale = m[i][i]
        assert abs(scale) > 0.1
        m[i] = [x / scale for x in m[i]]
        for j in range(3):
            if j != i:
                f = m[j][i]
                m[j] = [x - f * y for x, y in zip(m[j], m[i])]
    return [r[3:] for r in m]


def calibrate(ordinary, bank):
    weights = []
    params = []
    cal = ordinary["ordinary_contacts_per_standard"]
    eps = 4 * math.sqrt(math.log(2 * 120 / 0.01) / (2 * cal))
    for port in ordinary["ports"]:
        norms = []
        for seam in port["seams"]:
            row = []
            for pair in seam["cartesian_standards"]:
                assert all(sum(k) == cal for k in pair)
                energies = [(r[1] + 2 * r[2]) / cal for r in pair]
                row.append(energies[1] - energies[0])
            norms.append(row)
            raw = seam["sign_source_sink_controls"]
            for controls in raw.values():
                for joint in controls:
                    assert sum(v for g in joint for r in g for v in r) == 2**20
        gr = inverse(prod(transpose(norms), norms))
        left = prod(gr, transpose(norms))
        g = prod(transpose(left), left)
        weights.append([1] + [-v / bank**2 for r in g for v in r])
        trace = sum(gr[j][j] for j in range(3))
        # Gershgorin bounds the true measured inverse spectrum independently;
        # the more precise archived spectral norm must lie below this certificate.
        normbound = math.sqrt(max(sum(abs(y) for y in r) for r in gr))
        eta = port["eta"]
        assert 0 < eta <= math.sqrt(15) * eps * normbound + 1e-12
        u = 2 * eta + eta * eta
        v = 4 / bank * trace
        c = 2 * (1 + eta) ** 2 * v + v * v
        assert abs(u - port["u"]) < 2e-10 and abs(c - port["c"]) < 1e-8
        params.append((u, c))
    return weights, params


def root(hist, alpha, target, offset):
    left = -10.0
    right = 10.0
    for _ in range(80):
        mu = (left + right) / 2
        score = 0.0
        for level, n in hist:
            q = alpha * ((level + offset) / 1024 - mu)
            score += n * math.copysign(math.log1p(abs(q) + q * q / 2), q)
        if score > target:
            left = mu
        else:
            right = mu
    return (left + right) / 2


def calorimeter():
    r = receipt("calorimetry.json")
    n = r["n"]
    qlo, qhi = sorted(-k for k in r["source_price_interval"])
    for lab in r["labs"]:
        weights, params = calibrate(lab["calibration"], r["bank"])
        (u, ca), (w, cb) = params
        bias = u + w + u * w
        var = 2 * (
            (1 + 2 * bias) ** 2 / 4
            + ca * (2 / 3 + 2 * w + w * w)
            + cb * (1 / 3 + 2 * u + u * u)
            + ca * cb
        )
        for i, data in enumerate(lab["comparison"]):
            means = []
            for arm in lab["arms"]:
                raw = arm[i]
                table = raw["integer_cross_moments"]
                assert table[0][0] == n
                ans = (
                    sum(
                        x * y * v
                        for x, row in zip(weights[0], table)
                        for y, v in zip(weights[1], row)
                    )
                    / n
                )
                assert abs(ans - raw["score_mean"]) < 2e-8
                means.append(ans)
                for port in raw["ports"]:
                    for bins in port["all_level_counts_by_direction_copy_sourceword"]:
                        for group in bins:
                            assert sum(sum(row) for row in group) == n * r["bank"]
            delta = means[0] - means[1]
            assert abs(delta - data["mean_difference"]) < 2e-8
            hist = data["binned_score_difference"]
            assert sum(k for _, k in hist) == n
            ell = math.log(2 * 4 / 0.01)
            alpha = math.sqrt(2 * ell / (n * var))
            margin = n * alpha**2 * var / 2 + ell
            lo = (root(hist, alpha, margin, 0) - 2 * bias) * qlo
            hi = (root(hist, alpha, -margin, 1) + 2 * bias) * qhi
            assert (
                abs(lo - data["independently_priced_nats"][0]) < 1e-8
                and abs(hi - data["independently_priced_nats"][1]) < 1e-8
            )
            assert 0 < lo < math.log(2) / 12 < hi
            print(
                "Calorimetric comparison",
                lab["seed"],
                (0, 32)[i],
                round(delta, 6),
                "dimensionless, independently priced interval",
                round(lo, 6),
                round(hi, 6),
            )


def gated_energy():
    r = receipt("paid-energy.json")
    n = r["n"]
    gap = sum(r["positive_local_prices"]) / 2
    for lab in r["labs"]:
        for gate, expected in [
            ("always", 0),
            ("both_middle", -1 / 12),
            ("middle_circular", 1 / 8),
            ("turn_disabled", 0),
            ("separate", 0),
        ]:
            raw = []
            for arm in lab["arms"]:
                total = paid = 0
                for rec in arm["word_disposition"]:
                    w = rec["source_word"]
                    entrada = ((0, 1), (0, 2), (1, 1), (1, 2))[w]
                    for group in rec["tag_splits"]:
                        inst = group["instruments"][gate]
                        s = 0
                        for outcome, k in inst["two_sign_source_sink_counts"]:
                            a, b = divmod(outcome, 18)
                            s += k
                            incoming = ((a % 9) // 3 + a % 3, (b % 9) // 3 + b % 3)
                            assert incoming == entrada
                            if not inst["open"]:
                                assert a % 3 + b % 3 == 0
                            paid += k * (a % 3 + b % 3)
                        assert s == group["starts"]
                        total += s
                assert total == n
                raw.append(paid)
            delta = (raw[1] - raw[0]) / n
            sample = lab["high_minus_low"][gate]
            assert abs(delta - sample["level_difference"]) < 1e-8
            lo, hi = sample["interval"]
            assert lo < expected * gap < hi
            print(
                "Paid to cold sinks",
                lab["seed"],
                gate,
                raw,
                "on",
                n,
                "starts per arm, delta priced",
                round(delta * gap, 6),
            )


def radar():
    r = receipt("geometry-and-energy.json")
    n = r["opportunities_per_edge"]
    half = math.sqrt(math.log(2 * r["risk_family"] / 0.01) / (2 * n))
    for lab in r["labs"]:
        for a, arm in enumerate(lab["arms"]):
            estimates = []
            heat = []
            for config in arm:
                scans = []
                for rec in config["edges"]:
                    count = rec["word_switch_comparison_reference"]
                    t = [
                        sum(
                            word[z][1][k]
                            for word in count
                            for z in (0, 1)
                            for k in (0, 1)
                        ),
                        sum(
                            word[z][k][1]
                            for word in count
                            for z in (0, 1)
                            for k in (0, 1)
                        ),
                    ]
                    assert sum(sum(row) for w in count for z in w for row in z) == n
                    scans.append([v / n for v in t])
                estimates.append(scans)
                table = config["source_edge_joint_word_switch_signs_sink_levels"]
                k = 0
                paid = 0
                for w in table:
                    for z in w:
                        for i in z:
                            for j in i:
                                for la, row in enumerate(j):
                                    for lb, v in enumerate(row):
                                        k += v
                                        paid += v * (la + lb)
                assert k == n
                heat.append(paid / n)
                assert (
                    min(
                        x[1]
                        for d in config["angular_deficits_and_simultaneous_lower"]
                        for x in d
                    )
                    > 0
                )
            bounds = []
            for j in (0, 1):
                groups = [
                    ((v[j] - half) / (w[j] + half), (v[j] + half) / (w[j] - half))
                    for v, w in zip(*estimates)
                ]
                lo = max(x[0] for x in groups) ** 3
                hi = min(x[1] for x in groups) ** 3
                assert lo < (2, 1)[j] < hi
                bounds.append((lo, hi))
            assert bounds[0][0] > bounds[1][1]
            print(
                "Two range surveys and actual deposited energy",
                lab["seed"],
                a,
                "volume intervals",
                bounds,
                "sink gap counts per start",
                heat,
            )


if __name__ == "__main__":
    calorimeter()
    gated_energy()
    radar()
