"""Directional retained-clock calorimetry on the fixed Gibbs seam."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
F = HERE.parent / "full_credit"
sys.path.insert(0, str(F))
from experiment import agreement, candidate, paths, registrations, turns  # noqa: E402
from work import clock, signed_axis  # noqa: E402

B = 128
N = 16384
CAL = 2**36
ALPHA = 0.01


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def save(name, record, write):
    target = HERE / name
    value = json.loads(
        json.dumps(record, allow_nan=False),
        parse_float=lambda x: float(f"{float(x):.9g}"),
    )
    if write:
        target.write_text(json.dumps(value, separators=(",", ":")) + "\n")
    else:
        assert json.loads(target.read_bytes()) == value, name


def roots():
    return [
        [
            (a, b)
            for b in sorted(
                y if x == a else x for x, y in candidate.LABELLING if a in (x, y)
            )
        ]
        for a in (0, 5)
    ]


def sink_counts(rng, n, p):
    # Averaged over both retained signs: the sink has (rho_source+rho_cold)/2
    # on its clock diagonal. Keep every sink level on original starts.
    p1 = np.clip(p[..., 1] / 2, 0, 1)
    first = rng.binomial(n, p1)
    second = rng.binomial(n - first, np.clip((p[..., 2] / 2) / (1 - p1), 0, 1))
    return np.stack([n - first - second, first, second], axis=-1)


def bulk(z, modes):
    return np.abs(z @ modes.conj()) ** 2


def branch_test(edge, modes, stock, turn, retained):
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    first = np.r_[stock, [0, 0, 0]]
    basis = np.vstack([modes, np.zeros((3, 3))])
    cold = basis[:, 0]
    joint = np.kron(first, cold)
    matrix = np.zeros((2, 3, 3))
    for index, sign in enumerate([1, -1]):
        setting = math.sqrt(2) if sign < 0 and turn else 0
        ops = candidate.pair_kraus(candidate.seam_kraus(edge, setting))
        vec = (joint + sign * swap @ joint) / 2
        if not retained:
            vec = joint * np.linalg.norm(vec)
        for op in ops:
            rotated = (op @ vec).reshape(6, 6)
            matrix[index] += abs(basis.conj().T @ rotated @ basis.conj()) ** 2
    assert abs(matrix.sum() - 1) < 2e-13
    return matrix


def commission(seed):
    rng = np.random.default_rng(seed)
    axes = []
    public = []
    spin = [np.linalg.eigh(1j * candidate.hat(q))[1] for q in np.eye(3)]
    eps = 4 * math.sqrt(math.log(2 * 120 / 0.01) / (2 * CAL))
    for edges in roots():
        settings = []
        observed = []
        for edge in edges:
            gap, n, _, modes = signed_axis(edge)
            cal = clock(edge, rng)
            per = []
            observed_row = []
            for m in spin:
                counts = [
                    sink_counts(rng, CAL, bulk(z, modes)).tolist()
                    for z in m[:, [0, 2]].T
                ]
                y = [2 * (c[1] + 2 * c[2]) / CAL - 1 for c in counts]
                observed_row.append((y[1] - y[0]) / 2)
                per.append(counts)
            # Literal 36-dimensional energy in the full two-sector basis.
            h = np.zeros((6, 6), complex)
            for b in (0, 1):
                sl = slice(3 * b, 3 * b + 3)
                w = candidate.seam_kraus(edge, math.sqrt(2))[b][sl, sl]
                from scipy.spatial.transform import Rotation

                r = Rotation.from_matrix(w.real).as_rotvec()
                g = np.linalg.norm(r)
                h[sl, sl] = g * np.eye(3) + 1j * candidate.hat(r)
            total = np.kron(h, np.eye(6)) + np.kron(np.eye(6), h)
            swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
            branches = [
                u @ (np.eye(36) + s * swap) / 2
                for s in (1, -1)
                for u in candidate.pair_kraus(
                    candidate.seam_kraus(edge, 0.0 if s == 1 else math.sqrt(2))
                )
            ]
            assert (
                np.max(abs(sum(k.conj().T @ k for k in branches) - np.eye(36))) < 2e-13
            )
            assert max(np.max(abs(total @ k - k @ total)) for k in branches) < 2e-13
            controls = {}
            for label, retained, turn in [
                ("retained", True, True),
                ("separate", False, True),
                ("turn_disabled", True, False),
            ]:
                rows = []
                for z in [
                    *modes.T,
                    (modes[:, 0] + 1j * modes[:, 2]) / math.sqrt(2),
                    spin[0][:, 1],
                ]:
                    joint = branch_test(edge, modes, z, turn, retained)
                    marginal = joint.sum(axis=(0, 1))
                    expected = bulk(z, modes) / 2
                    expected[0] += 0.5
                    assert np.allclose(
                        marginal, expected if retained else [1, 0, 0], atol=1e-13
                    )
                    p = joint.ravel()
                    rows.append(
                        rng.multinomial(2**20, p / p.sum()).reshape(2, 3, 3).tolist()
                    )
                controls[label] = rows
            assert np.max(abs(n - observed_row)) < eps
            settings.append(
                {
                    "edge": edge,
                    "gap": gap,
                    "ramsey": cal,
                    "cartesian_standards": per,
                    "sign_source_sink_controls": controls,
                }
            )
            observed.append(observed_row)
        normals = np.array(observed)
        inverse = np.linalg.pinv(normals)
        eta = np.linalg.norm(inverse, 2) * math.sqrt(15) * eps
        u = 2 * eta + eta**2
        v = 4 / B * np.trace(np.linalg.inv(normals.T @ normals))
        c = 2 * (1 + eta) ** 2 * v + v * v
        axes.append(
            {
                "map": inverse,
                "operator": inverse.T @ inverse,
                "n": normals,
                "u": u,
                "c": c,
                "eta": eta,
            }
        )
        public.append(
            {
                "seams": settings,
                "measured_normals": normals.tolist(),
                "inverse": inverse.tolist(),
                "u": u,
                "c": c,
                "eta": eta,
            }
        )
    return axes, {
        "seed": seed,
        "ordinary_contacts_per_standard": CAL,
        "epsilon_y": eps,
        "ports": public,
    }


def cp(k, n, f):
    tail = 0.01 / (2 * f)
    return [
        0 if k == 0 else beta.ppf(tail, k, n - k + 1),
        1 if k == n else beta.ppf(1 - tail, k + 1, n - k),
    ]


def read(stocks, source, axes, frames, modes, seed, arm, epoch):
    rng = np.random.default_rng([seed, arm, epoch, 5])
    truth = [source // 2 == 1, source % 2 == 0]
    rows = []
    scores = []
    mub = []
    tensors = []
    reg = {}
    for index, (z, edges, ax) in enumerate(zip(stocks, roots(), axes)):
        sample = []
        suff = []
        for edge in edges:
            d = signed_axis(edge)[3]
            p = bulk(z, d)
            both = [sink_counts(rng, B, p) for _ in (0, 1)]
            y = np.array([2 * (a[:, 1] + 2 * a[:, 2]) - B for a in both]).T
            sample.append(y)
            suff.append(
                [[a[source == w].sum(axis=0).tolist() for w in range(4)] for a in both]
            )
        sample = np.array(sample).transpose(1, 2, 0).astype(np.int64)
        outer = sample[:, 0, :, None] * sample[:, 1, None, :]
        tensors.append(
            np.column_stack([np.ones(N, dtype=np.int64), outer.reshape(N, 25)])
        )
        s1 = (sample[:, 0, :] / B) @ ax["map"].T
        s2 = (sample[:, 1, :] / B) @ ax["map"].T
        h = 1 - (s1 * s2).sum(axis=1)
        scores.append(h)
        ztag = rng.binomial(512, agreement(z, z, frames)) > 192
        mub.append(ztag)
        rows.append(
            {
                "all_level_counts_by_direction_copy_sourceword": suff,
                "threshold_errors": int(np.sum((h > 0.5) != truth[index])),
                "mub_errors": int(np.sum(ztag != truth[index])),
                "mean_h": float(h.mean()),
            }
        )
    prod = scores[0] * scores[1]
    tag = (scores[0] > 0.5) & (scores[1] > 0.5)
    counter = np.bincount((mub[0] & mub[1]).astype(int) * 2 + tag, minlength=4)
    # An independent actual cold sink at each endpoint of the original clock.
    for retained in (True, False):
        delivered = []
        for z in stocks:
            p = bulk(z, modes)
            all_counts = (
                sink_counts(rng, 1, p) if retained else np.tile([1, 0, 0], (N, 1))
            )
            delivered.append(all_counts.argmax(axis=1))
        event = delivered[0] * 3 + delivered[1]
        reg["retained" if retained else "separate"] = [
            np.bincount(event[source == w], minlength=9).reshape(3, 3).tolist()
            for w in range(4)
        ]
    return {
        "ports": rows,
        "matched_mub_and_heat_tags": counter.tolist(),
        "single_original_clock_joint_sinks": reg,
        "score_mean": float(prod.mean()),
        "integer_cross_moments": (tensors[0].T @ tensors[1]).tolist(),
    }, prod


def acquire(seed, arm, axes, frames, modes, gates):
    rng = np.random.default_rng([seed, arm, 0])
    marks = np.random.default_rng([seed, arm, 1])
    t = (-1, 1)[arm] / 24
    source = rng.choice(
        4, N, p=np.array([4, 2, 2, 1]) / 9 + t * np.array([1, -1, -1, 1])
    )
    stocks = [
        modes[:, np.array(k)[source]].T.copy() for k in ([0, 0, 1, 1], [1, 2, 1, 2])
    ]
    result = []
    products = []
    for ep in range(33):
        if ep in (0, 32):
            summary, delta = read(stocks, source, axes, frames, modes, seed, arm, ep)
            result.append(summary)
            products.append(delta)
        if ep < 32:
            for stock, edges in zip(stocks, paths()):
                for edge in edges:
                    selected = marks.integers(0, 2, N, dtype=np.uint8).astype(bool)
                    stock[selected] = stock[selected] @ gates[edge][0].T
    return result, products


def precision(x, axes, price):
    a, b = axes
    u, w = a["u"], b["u"]
    bias = u + w + u * w
    # For fixed words and bookings the product's conditional variance is
    # c_a * mean_b² + c_b * mean_a² + c_a*c_b. Its conditional mean differs
    # from the original binary marker by at most bias on each history.
    var = (
        (1 + 2 * bias) ** 2 / 4
        + a["c"] * (2 / 3 + 2 * w + w * w)
        + b["c"] * (1 / 3 + 2 * u + u * u)
        + a["c"] * b["c"]
    )
    V = 2 * var
    ln = math.log(2 * 4 / 0.01)
    alpha = math.sqrt(2 * ln / (N * V))
    margin = N * alpha * alpha * V / 2 + ln
    keys, counts = np.unique(np.floor(x * 1024).astype(int), return_counts=True)

    def cut(points, thresh):
        def f(mu):
            q = alpha * (points - mu)
            return np.sum(counts * np.sign(q) * np.log1p(abs(q) + q * q / 2)) - thresh

        return brentq(f, float(points.min() - 2), float(points.max() + 2))

    limits = [
        cut(keys / 1024, margin) - 2 * bias,
        cut((keys + 1) / 1024, -margin) + 2 * bias,
    ]
    prices = sorted(-k for k in price)
    unc = [
        min(p * q for p in limits for q in prices),
        max(p * q for p in limits for q in prices),
    ]
    ch = math.sqrt(V * 4 / (0.01 * N)) + 2 * bias
    return {
        "binned_score_difference": list(zip(keys.tolist(), counts.tolist())),
        "mean_difference": float(x.mean()),
        "v_difference": float(V),
        "chebyshev_fraction": [float(x.mean() - ch), float(x.mean() + ch)],
        "robust_fraction": limits,
        "independently_priced_nats": unc,
        "nominal_nats": math.log(2) * float(x.mean()),
        "two_arm_frame_bias": 2 * bias,
    }


def run():
    frames, modes, _ = registrations()
    gates = turns()
    charge = json.loads(
        (HERE.parent.parent / "native_signal/cap-meter.json").read_bytes()
    )
    labs = []
    for cal, seed in [(19190501, 19190503), (19190502, 19190504)]:
        axes, ordinary = commission(cal)
        arms = [acquire(seed, i, axes, frames, modes, gates) for i in (0, 1)]
        comparison = []
        for e in (0, 1):
            pr = precision(
                arms[0][1][e] - arms[1][1][e], axes, charge["residual_interval"]
            )
            c = []
            for arm in arms:
                joint = np.array(
                    arm[0][e]["single_original_clock_joint_sinks"]["retained"]
                ).sum(axis=0)
                k = int(joint[1, 1])
                c.append([k, *cp(k, N, 8)])
            pr["single_clock_two_one_gap_receipts"] = c
            assert pr["robust_fraction"][0] < 1 / 12 < pr["robust_fraction"][1]
            comparison.append(pr)
        labs.append(
            {
                "seed": seed,
                "calibration": ordinary,
                "arms": [a[0] for a in arms],
                "comparison": comparison,
            }
        )
    return {
        "protocols": {f: digest(HERE / f) for f in ("DESIGN.md", "PRECISION.md")},
        "n": N,
        "bank": B,
        "law_sha256": digest(candidate.__file__),
        "source_price_interval": charge["residual_interval"],
        "labs": labs,
    }


if __name__ == "__main__":
    c = argparse.ArgumentParser(description=__doc__)
    c.add_argument("--write", action="store_true")
    r = run()
    save("calorimetry.json", r, c.parse_args().write)
    for lab in r["labs"]:
        for ep, c in zip((0, 32), lab["comparison"]):
            print(
                lab["seed"],
                ep,
                c["nominal_nats"],
                c["independently_priced_nats"],
                c["single_clock_two_one_gap_receipts"],
            )
