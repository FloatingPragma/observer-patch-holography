"""Independent recomputation from the new studies' recorded counts and finite constructions."""

import gzip
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull
from scipy.spatial.transform import Rotation
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
OW = HERE.parents[2]
STUDY = OW / "gravity_geometry"


def read(path):
    return json.loads(path.read_bytes())


def ci(k, n, two_tail_part):
    return (
        0 if k == 0 else beta.ppf(two_tail_part, k, n - k + 1),
        1 if k == n else beta.isf(two_tail_part, k + 1, n - k),
    )


def vectors(phi):
    labels = [
        (0, 1, 2),
        (1, 2, 0),
        (-1, -2, 0),
        (0, -1, -2),
        (1, -2, 0),
        (2, 0, 1),
        (-2, 0, -1),
        (-1, 2, 0),
        (0, 1, -2),
        (2, 0, -1),
        (-2, 0, 1),
        (0, -1, 2),
    ]
    return np.array(
        [[np.sign(x) * phi if abs(x) == 2 else x for x in v] for v in labels]
    )


def rot(v, a, b):
    axis = math.sqrt(2) * (v[a] + v[b]) + np.cross(v[a], v[b])
    return Rotation.from_rotvec(-math.pi * axis / 20).as_matrix()


def row19():
    d = STUDY / "row19_overlap/full_credit"
    tag = read(d / "polarization-records.json")
    gap = math.log(2)
    readings = []
    cap = read(STUDY / "native_signal/cap-meter.json")
    reference = np.asarray(cap["reference_and_held_joint_counts"])[0]
    calibrated_price = math.log(reference[2, 0] / reference[1, 0])
    for lab in tag["labs"]:
        groups = lab["arms"]
        item = {}
        for label in ("native", "independent", "changed"):
            raw = [g["panels"]["32"][label] for g in groups]
            hits = [g["tagged"] for g in raw]
            obs = gap * (hits[0] / raw[0]["trials"] - hits[1] / raw[1]["trials"])
            item[label] = {
                "held_tags": hits,
                "collar": obs,
                "source_calibrated_collar": obs * calibrated_price / gap,
            }
            if label == "native":
                assert abs(obs - gap / 12) < 0.011
                for g in raw:
                    for j, dist in enumerate(g["agreements_per_endpoint"]):
                        assert sum(c for n, c in dist) == g["trials"]
                        assert (
                            sum(c for n, c in dist if n > 192)
                            == g["tag_counts_and_scored_errors"][j][0]
                        )
        readings.append(item)
    n = tag["n_per_arm"]
    k0, k1 = readings[-1]["native"]["held_tags"]
    tail = 0.01 / (2 * 2 * 2 * 3 * 4 * 4)
    r0, r1 = ci(k0, n, tail), ci(k1, n, tail)
    e = 4 * math.exp(-16)
    prior_n = reference.sum()
    a = reference[1, 0] / prior_n
    b = reference[2, 0] / prior_n
    eps = math.sqrt(math.log(100 / 0.01) / (2 * prior_n))
    calibrated_interval = [
        (r0[0] - r1[1] - e) * math.log((b - eps) / (a + eps)),
        (r0[1] - r1[0] + e) * math.log((b + eps) / (a - eps)),
    ]
    assert np.allclose(
        calibrated_interval,
        read(d / "literal-and-calibrated.json")[
            "held_transported_charge_in_nats_with_calibration"
        ],
        rtol=0,
        atol=1e-9,
    )
    # Build the four unbiased bases from quadratic phases rather than importing the meter.
    w = np.exp(2j * math.pi / 3)
    modes = np.arange(3)
    bases = [np.eye(3)] + [
        w ** (a * modes[:, None] ** 2 + modes[:, None] * modes[None, :]) / math.sqrt(3)
        for a in range(3)
    ]
    M = np.zeros((9, 9), dtype=complex)
    for b in bases:
        for z in b.T:
            y = np.kron(z, z.conj())
            M += np.outer(y, y.conj()) / 4
    sing = np.eye(3).ravel()
    assert np.allclose(M, (np.eye(9) + np.outer(sing, sing)) / 4, atol=1e-14)
    # Calculate the sharp one-copy Helstrom contrast from the concrete pair input
    # and the independently fair hold/rotate channel at each native service.
    v = vectors((1 + math.sqrt(5)) / 2)
    axis = math.sqrt(2) * (v[0] + v[5]) + np.cross(v[0], v[5])
    skew = np.cross(np.eye(3), axis).T
    eigenvectors = np.linalg.eigh(1j * skew)[1].T
    Ps = [np.outer(z, z.conj()) for z in eigenvectors]
    matrices = [Ps[0] - Ps[1], Ps[1] - Ps[2]]
    norms = []
    for seq, X in zip(tag["incident_paths"], matrices):
        for epoch in range(32):
            for a, b in seq:
                R = rot(v, a, b)
                X = (X + R @ X @ R.T) / 2
        norms.append(float(np.linalg.norm(X, ord="nuc")))
    sharp = norms[0] * norms[1] / 24
    upper = read(d / "one-copy-bound.json")["fixed_measurement_contrast_bounds"]["32"][
        "tv_upper"
    ]
    assert 0 < sharp <= upper < 1e-3
    direct = read(d / "dilation-readings.json")
    native = read(d / "native-clock-readings.json")
    clocks = {}
    for label, bank, key, scores in [
        ("projected", direct, "joint_counts", np.arange(-1, 2)),
        (
            "native",
            native,
            "joint_mark_words",
            2 * ((np.arange(8) & 1) - ((np.arange(8) >> 2) & 1)),
        ),
    ]:
        vals = []
        for arm in bank["arms"]:
            rec = arm[-1]
            n = np.array(rec[key])
            assert n.sum() == 65536
            outputs = {}
            for which, counts in [("all", n.sum(0)), ("tagged", n[1])]:
                means = [float((scores @ counts.sum(i)) / counts.sum()) for i in (1, 0)]
                for m, out in zip(means, rec[which]):
                    assert abs(m - out["mean"]) < 1e-8
                    if which == "tagged":
                        assert out["label_interval"][0] < 0 < out["label_interval"][1]
                outputs[which] = means
            vals.append(outputs)
        clocks[label] = vals
    E2 = [Fraction(1), Fraction(5, 3)]
    pressure = [1 - e for e in E2]
    gravity = [1 + 3 * p for p in pressure]
    assert gravity == [1, -1]
    return dict(
        held32=readings,
        held32_with_calibration_at_least_98=calibrated_interval,
        sharp_one_copy_contrast=sharp,
        certified_upper=upper,
        fresh_clock_means_after_32=clocks,
        active_sources_for_initial_equal_energy=[int(x) for x in gravity],
    )


def length(s, b):
    purity = lambda u, v: (u * v + (1 - u) * (1 - v)) / 3
    neg = lambda u, v: (1 - purity(u, v)) / 2
    return 1 / (2 * neg(s, b) * (1 - neg(s, s) * neg(b, b)))


def shape(a, b, m):
    radius = m / (2 * math.sin(math.pi / 5))
    separation = math.sqrt(m * m - (2 * radius * math.sin(math.pi / 10)) ** 2)
    vertices = [
        (0, 0, separation / 2 + math.sqrt(a * a - radius**2)),
        (0, 0, -separation / 2 - math.sqrt(b * b - radius**2)),
    ]
    for side in range(2):
        for j in range(5):
            angle = 2 * math.pi * (j + side / 2) / 5
            vertices.append(
                (
                    radius * math.cos(angle),
                    radius * math.sin(angle),
                    (-1) ** side * separation / 2,
                )
            )
    h = ConvexHull(vertices)
    assert len(h.simplices) == 20
    return h.area, h.volume


def row26():
    d = STUDY / "row26_stationarity/full_credit"
    tags = read(d / "two-tags.json")
    remaining = {}
    for panel in tags["panels"]:
        source = f"0,{panel['partner']}"
        for age, ledger in panel["epochs"].items():
            assert sum(ledger["occupied_pairs"].values()) == tags["n"]
            if not panel["exchange_control"]:
                assert ledger["occupied_pairs"] == {source: tags["n"]}
        rem = panel["epochs"]["16"]["occupied_pairs"][source]
        label = "exchange" if panel["exchange_control"] else "native"
        remaining[f"{panel['graph_distance']}_{label}"] = rem
    assert [remaining[f"{i}_native"] for i in (1, 2, 3)] == [8192] * 3
    assert all(0 < remaining[f"{i}_exchange"] < 160 for i in (1, 2, 3))
    polar = read(d / "polarization-repeat.json")
    reference, left, right = polar["banks"]
    freq = lambda b: np.asarray(b["six"]) / sum(b["six"])
    contrast = float((freq(right) - freq(left)) @ (-np.log(freq(reference))) * 16)
    assert abs(contrast - polar["score"]) < 1e-12 and polar["score_99"][0] > 0
    # Sector projectors commute with native sector-preserving rotations.
    # Check the claimed 24 single-triplet irreducibility witnesses separately.
    phi = (1 + math.sqrt(5)) / 2
    algebra = read(d / "algebra.json")
    cross_sq = []
    for p in algebra["panels"]:
        v = vectors([phi, 1 - phi][p["sector"]])
        axes = []
        for name in ("first", "second"):
            A, B = (rot(v, *e) for e in p[name])
            C = A @ B @ A.T @ B.T
            axes.append(
                np.array([C[2, 1] - C[1, 2], C[0, 2] - C[2, 0], C[1, 0] - C[0, 1]])
            )
        sq = float(np.linalg.norm(np.cross(*axes)) ** 2)
        lo, hi = map(float, p["axis_cross_squared"])
        assert lo < sq < hi
        cross_sq.append(sq)
    banks = read(d / "matched-material.json")
    clock = read(d / "full-clock.json")
    edges = np.array(clock["edges"])
    measured = {}
    h_s = {}
    matched = {}
    reference = shape(length(0.25, 0.5), length(0.25, 0.5), length(0.5, 0.5))
    import itertools

    def normalized(q):
        aa, vv = q
        return aa * (reference[1] / vv) ** (2 / 3)

    for panel, material in zip(clock["panels"], banks["panels"], strict=True):
        assert (panel["name"], panel["t"]) == (material["name"], material["t"])
        if panel["name"] not in ("ordinary", "unscaled_volume"):
            continue
        keys = [np.any(edges == i, axis=1) for i in (0, 3)]
        keys.append(~(keys[0] | keys[1]))
        words = np.array(panel["sign_words"])
        active = words[:, [1, 3, 5]].sum(axis=1)
        ticks = np.asarray(panel["independent_ticks"])
        lengths = [float(ticks[k].sum() / active[k].sum()) for k in keys]
        a, v = shape(*lengths)
        assert panel["area_joint_99"][0] < a < panel["area_joint_99"][1]
        assert panel["volume_joint_99"][0] < v < panel["volume_joint_99"][1]
        probs = np.stack([freq(x) for x in material["banks"]])
        ent = float((-probs * np.log(probs)).sum())
        measured[panel["t"]] = [a, v]
        boxes = []
        for group in keys:
            size = float(words[group].sum())
            f, h = active[group].sum() / size, ticks[group].sum() / size
            width = math.sqrt(math.log(2 * 32768 / 0.01) / (2 * size))
            boxes.append([(h - width) / (f + width), (h + width) / (f - width)])
        # Monotonicity on the measured shape box is certified in the calculation.
        # Here a convex-hull mesh determines its values at all eight corners.
        extrema = [normalized(shape(*xyz)) for xyz in itertools.product(*boxes)]
        matched[panel["t"]] = [normalized((a, v)), min(extrema), max(extrema)]
        h_s[panel["t"]] = ent
    sec = {}
    for h in (1 / 64, 1 / 32):
        h_der = (h_s[h] - h_s[-h]) / (2 * h)
        a_der = (measured[h][0] - measured[-h][0]) / (2 * h)
        v_der = (measured[h][1] - measured[-h][1]) / (2 * h)
        assert abs(h_der - banks["secants"][str(h)]["entropy"]) < 1e-10
        assert abs(v_der) < 0.005 and abs(a_der) < 0.005 and 2.1 < h_der < 2.3
        pos, neg = matched[h], matched[-h]
        center = (pos[0] - neg[0]) / (2 * h)
        enclosure = [(pos[1] - neg[2]) / (2 * h), (pos[2] - neg[1]) / (2 * h)]
        bounded = clock["secants"][f"unscaled_volume/{h}"]["scaled_area_joint_99"]
        assert (
            bounded[0] - 2e-9
            <= enclosure[0]
            < center
            < enclosure[1]
            <= bounded[1] + 2e-9
        ), (h, enclosure, center, bounded)
        if h == 1 / 32:
            assert enclosure[0] > 0
        sec[str(h)] = {
            "entropy": h_der,
            "raw_clock_area": a_der,
            "raw_clock_volume": v_der,
            "fixed_volume_shape_area": center,
            "fixed_volume_shape_area_joint_99": enclosure,
        }
    # All three independent range derivatives can be obtained from the exact
    # comparison probability, even for complex infinitesimals (no subtractive loss).
    z = 1e-20j
    ls = length(0.25 + z, 0.5).imag / z.imag
    lb = length(0.25, 0.5 + z).imag / z.imag
    mb = length(0.5 + z, 0.5 + z).imag / z.imag
    assert abs(mb) < 1e-15 and ls > 0 and lb < 0
    compensator = -ls / lb
    assert abs(ls + lb * compensator) < 1e-15
    # A change of pole length at fixed belt has a positive volume derivative.
    h = 1e-5
    L = length(0.25, 0.5)
    m = length(0.5, 0.5)
    vp = (shape(L + h, L + h, m)[1] - shape(L - h, L - h, m)[1]) / (2 * h)
    assert vp > 1
    return dict(
        final_pairs_at_initial_addresses=remaining,
        min_irreducibility_witness=min(cross_sq),
        repeat_anisotropic_score=contrast,
        baseline_mesh=reference,
        volume_response_to_polar_length=vp,
        compensating_belt_slope=compensator,
        fixed_geometric_tangent=0.0,
        analytical_entropy_tangent=2 * math.log(3),
        held_readout_secants=sec,
    )


def row27():
    d = STUDY / "row27_metric/full_credit"
    radar = read(d / "radar.json")
    wit = read(d / "witnesses.json")
    den = wit["denominator"]
    coverage = wit["bin_family_alpha"] / (2 * wit["bin_family"])
    out = {}
    with np.load(d / "native-times.npz", allow_pickle=False) as a:
        assert sum(v.shape[0] for v in a.values()) == 73728
        for sensor, det in enumerate(("internal", "polarimeter")):
            replies = {}
            for case, code in [("quiet", 6), ("low", 8), ("high", 9)]:
                for group in (16, 64):
                    k = 256 if group == 16 else 64
                    report = radar["results"][f"{det}_{case}_t64_k{group}"]["held"]
                    rng = np.random.default_rng(
                        911491 + 524287 * code + 20483 * sensor + 311 * 64 + 13 * group
                    )
                    X, Y, tf, tr, mf, mr = rng.integers(0, 2, (6, k), dtype=np.uint8)
                    scores = []
                    for direction in (0, 1):
                        rail = [
                            (
                                a[f"b1_d{direction}_c{code}_s{i}"][:, sensor].reshape(
                                    -1, group
                                )
                                <= 64
                            ).sum(1)
                            for i in (0, 1)
                        ]
                        scores.append(rail[1] - rail[0])

                    # If the signal wins the vote, the launched rail identifies the input.
                    # If it loses, the other bit wins. A tied vote uses the fair receiver bit.
                    def decide(bits, margins, ties):
                        return np.where(margins == 0, ties, bits ^ (margins < 0))

                    at_remote = decide(X, scores[0], tf)
                    at_home = decide(at_remote ^ Y, scores[1], tr) ^ X
                    shuffle = (
                        decide(decide(X ^ mf, scores[0], tf) ^ Y ^ mr, scores[1], tr)
                        ^ X
                    )
                    observed = {
                        k: np.unpackbits(
                            np.frombuffer(bytes.fromhex(v), dtype=np.uint8),
                            bitorder="little",
                        )
                        for k, v in report["bits_hex"].items()
                    }
                    assert all(
                        np.array_equal(v, observed[name])
                        for name, v in [
                            ("challenge", X),
                            ("private_reply", Y),
                            ("received", at_remote),
                            ("answer", at_home),
                            ("shuffled_answer", shuffle),
                        ]
                    )
                    replies[f"{case}_{group}"] = [
                        int(np.count_nonzero(at_home != Y)),
                        int(np.count_nonzero(shuffle != Y)),
                        k,
                    ]
            out[det] = replies
        for direction, name in enumerate(("forward", "return")):
            loc = wit["results"][name]
            pm = {}
            for source, code in [("quiet", 6), ("low", 8), ("high", 9)]:
                report = loc["sources"][source]
                marg = np.array(report["admissible_receiver_masses"])
                for rail in range(2):
                    raw = np.concatenate(
                        [a[f"b{b}_d{direction}_c{code}_s{rail}"] for b in (0, 1)]
                    )
                    bins = np.searchsorted(wit["deadlines"], raw)
                    counts = np.bincount(bins[:, 0] * 6 + bins[:, 1], minlength=36)
                    assert counts.tolist() == report["observed_counts"][rail]
                    lohi = np.array([ci(int(n), len(raw), coverage) for n in counts])
                    assert np.all(marg[rail] / den >= lohi[:, 0]) and np.all(
                        marg[rail] / den <= lohi[:, 1]
                    )
                pm[source] = {}
                for lab in ("common", "high_earlier", "high_later"):
                    table = np.zeros((36, 36), dtype=np.int64)
                    for bg, ps, mass in report[lab]:
                        assert mass >= 0
                        table[bg, ps] += mass
                    assert table.sum() == den
                    assert np.array_equal(table.sum(1), marg[0])
                    measured = np.zeros(36, dtype=np.int64)
                    for (bg, ps), mass in np.ndenumerate(table):
                        t = min(bg // 6, ps // 6) * 6 + min(bg % 6, ps % 6)
                        measured[t] += mass
                    assert np.array_equal(measured, marg[1])
                    pm[source][lab] = table.sum(0)
            assert np.array_equal(pm["quiet"]["common"], pm["low"]["common"])
            assert np.array_equal(pm["low"]["common"], pm["high"]["common"])
            effects = [
                float((pm["high"][lab][:18].sum() - pm["low"][lab][:18].sum()) / den)
                for lab in ("high_later", "common", "high_earlier")
            ]
            assert effects[0] < -0.1 and effects[1] == 0 and effects[2] > 0.1
            out[name + "_possible_high_minus_low_by_48"] = effects
    hel = read(d / "helicity.json")
    marks = 0
    for value in hel["results"].values():
        paired = value["paired"]
        assert len(paired["per_trial_digests"]) == paired["histories"] == 64
        marks += paired["public_marks_compared"]
    assert marks == 96 * hel["contacts_per_sweep"] * 256 == 15777792
    plus = np.array([1, 1j, 0]) / math.sqrt(2)
    minus = plus.conj()
    rng = np.random.default_rng(927)
    for i in range(32):
        real = rng.normal(size=3)
        real /= np.linalg.norm(real)
        assert (
            abs(abs(np.vdot(real, plus)) ** 2 - abs(np.vdot(real, minus)) ** 2) < 1e-14
        )
    p = [(1 - abs(np.vdot(plus, z)) ** 2) / 2 for z in (plus, minus)]
    assert np.allclose(p, [0, 0.5])
    out["helicity"] = {
        "paired_public_marks_in_supplied_tape_digests": marks,
        "adjacent_reference_counts": [
            r["negative_hits"] for r in hel["isolated_contact"]
        ],
    }
    return out


def directed_topology(data, level):
    pre = f"L{level}_"
    faces = data[pre + "adj"].astype(int)
    slots = data[pre + "back"].astype(int)
    n = len(faces)
    adj = (faces * 3 + slots).ravel()
    exists = faces.ravel() >= 0
    darts = np.flatnonzero(exists)
    assert np.array_equal(adj[adj[darts]], darts)
    for fld in ("first", "second"):
        arr = data[pre + fld].ravel()
        assert np.array_equal(arr[darts], arr[adj[darts]])
    turn = 3 * (adj // 3) + (adj + 1) % 3
    origin = data[pre + "seed"]
    here = int(origin[0]) * 3 + int(origin[1])

    def circuit(dart):
        result = [dart]
        for _ in range(6):
            if not exists[result[-1]]:
                raise ValueError("open circuit")
            v = int(turn[result[-1]])
            if v == dart:
                return result
            result.append(v)
        raise ValueError("invalid corner")

    assert len(circuit(here)) == 5
    for k in range(1, 20001):
        cycle = circuit(int(adj[here]))
        if len(cycle) == 5:
            return k
        assert len(cycle) == 6
        here = cycle[3]
    raise ValueError("endpoint missing")


def row28():
    d = STUDY / "row28_level/full_credit"
    paths = {}
    held = {}
    graph_control = False
    with np.load(d / "contacts.npz", allow_pickle=False) as f:
        for level in (0, 1, 2, 6, 12, 13):
            dlen = directed_topology(f, level)
            assert dlen == 1 << level
            paths[level] = dlen
            if level:
                stars = f[f"L{level}_stars"].astype(np.int64)
                central, other, pair, back, word1, word2, word3, word4 = (
                    stars.transpose(2, 0, 1)
                )
                assert np.all(word1 == word2) and np.all(word3 == word4)
                j, k = pair % 16, pair // 16
                assert np.all(k + 16 * j == back)
                unlike = ((central >> j) ^ (other >> k)) & 1
                cut = np.count_nonzero(unlike.sum(1) == 3)
                n = len(stars)
                if level >= 12:
                    lo, hi = ci(cut, n, 0.01 / 4)
                    held[level] = {
                        "isolated": int(cut),
                        "n": n,
                        "joint_99": [float(lo), float(hi)],
                    }
        # Change a matched public observation on one side only, leaving the assigned routing intact.
        broken = {k: f[k] for k in f.files if k.startswith("L2_")}
        broken["L2_first"] = broken["L2_first"].copy()
        broken["L2_first"][0, 0] ^= 1
        try:
            directed_topology(broken, 2)
        except AssertionError:
            graph_control = True
    assert graph_control
    # Read the original compressed posterior columns, independently of either package estimate.
    with gzip.open(d.parent / "bao-cmb-columns.txt.gz", "rt") as f:
        records = np.loadtxt(f)
    chains, w, h0, omega = records.T
    assert len(w) == 59891 and int(w.sum()) == 169444
    values = (
        3e122
        * omega
        * (h0 * 1e3 * 1.616255e-35 / (299792458 * 3.0856775814913673e22)) ** 2
    )
    order = np.argsort(values)
    q = values[order][
        np.searchsorted(w[order].cumsum(), [w.sum() * 0.025, w.sum() * 0.975])
    ]
    mean = np.average(values, weights=w)
    sd = np.sqrt(np.average((values - mean) ** 2, weights=w))
    base = 3 * math.pi * 1e122 / (5 * 1.6309682414 * 4**202)
    wanted = (1 - base / q).tolist()
    deltas = {}
    for level, h in held.items():
        x = h["isolated"] / h["n"]
        deltas[level] = base / (1 - x)
        assert h["joint_99"][0] > wanted[1]
    # Enumerate the symmetric trivalent two-cell star sharing one edge.
    import itertools

    signs = np.array(list(itertools.product((0, 1), repeat=5)))
    I = np.prod(signs[:, :3], axis=1)
    J = np.prod(signs[:, 2:], axis=1)
    var = I.var()
    cov = np.mean(I * J) - np.mean(I) * np.mean(J)
    variance_coeff = var + 3 * cov
    assert variance_coeff == 5 / 32
    N = 20 * 4**202
    expected = base / (1 - 0.125)
    return dict(
        measured_paths=paths,
        isolated_samples=held,
        base=base,
        conditional_cut_correction=expected,
        weighted_posterior_95=q.tolist(),
        posterior_offsets=[(base - mean) / sd, (expected - mean) / sd],
        necessary_loss_interval=wanted,
        held_amplitudes=deltas,
        variance_coefficient=variance_coeff,
        preparation_bound=variance_coeff / (N * (0.125 - wanted[1]) ** 2),
        one_sided_corruption_detected=graph_control,
    )


def main():
    print(
        json.dumps(
            {"OW-19": row19(), "OW-26": row26(), "OW-27": row27(), "OW-28": row28()},
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
