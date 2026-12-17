"""Independent local synchronization on the sharp two-colour strict release."""

import itertools
import json
from functools import lru_cache
from hashlib import sha256
from math import exp, pi, sqrt

import numpy as np
from flint import acb, acb_mat, arb, ctx
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from ...dynamics import Sector
from ...openwave.row_26 import probe_rank
from . import drift_clock as drift

HERE = drift.beat.HERE
COUNT = 15
M = 16384
P = 16
N = P * (M - 1) + 1
EPS = 7e-7


def apparatus():
    source, _record, small, S, _, b, _, U = drift.apparatus()
    holders = source["guide"]
    labels = [2, 4, 5, 3, 1]
    s = Sector(small.edges, dict(zip(holders, labels, strict=True)), small.fluxes[0])
    assert s.exterior == (0,) * 5 and s.layers == small.layers
    W = np.array(s.words)[:, [s.owners.index(i) for i in holders]]
    quotient = W.copy()
    quotient[W <= 3] = 1
    group = np.argwhere(np.all(quotient[:, None, :] == S[None, :, :], axis=-1))[:, 1]
    assert np.all(np.bincount(group) == 6)
    x = b[group] * np.all(W[:, [0, 3, 4]] == [2, 3, 1], axis=1)
    steps = [expm(-1j * s._generator(m)) for m in s.layers]
    R = steps[2] @ steps[1] @ steps[0]
    return source, s, W, x, R, small, S, b, U, group


def enclose(s):
    n = len(s.words)
    X = acb_mat(np.eye(n, dtype=int).tolist())
    for wait, parts in probe_rank.updates(s):
        rows = [[wait[i] * x for x in row] for i, row in enumerate(X.tolist())]
        for part in parts:
            rows = [
                [a * u + b * v for u, v in zip(rows[i], rows[j], strict=True)]
                for i, (j, a, b) in enumerate(part)
            ]
        X = acb_mat(rows)
    return X


def split(W, group):
    rows = []
    for w in W:
        col = w[w <= 3].tolist()
        sign = (-1) ** sum(a > b for i, a in enumerate(col) for b in col[i + 1 :])
        # Reduced permutation on the three colour positions.
        j = col.index(1)
        rows.append((1, sign, int(j == 0) - int(j == 1), 1 - 3 * int(j == 2)))
    y = np.array(rows)
    blocks = [np.eye(20, dtype=int)[group] * v[:, None] for v in y.T]
    return blocks[:2] + [np.column_stack(blocks[2:])]


def restricted(X, K):
    cols = acb_mat(K.tolist())
    rows = cols.transpose()
    norm = (K * K).sum(axis=0)
    return acb_mat(
        [
            [a / int(n) for a in line]
            for n, line in zip(norm, (rows * X * cols).tolist(), strict=True)
        ]
    )


def certify(a, f, forecast):
    _, s, W, _, _, _, small_words, b, _, group = a
    with ctx.workprec(160):
        X = enclose(s)
        neutral, odd, mixed = split(W, group)
        S = restricted(X, neutral)
        z, V = S.eig(right=True)
        launch = acb_mat([[int(np.sign(x.real))] for x in b])
        u = V.conjugate().transpose() * launch
        w = [
            abs(u[j, 0]) ** 2 / (2 * sum(abs(V[i, j]) ** 2 for i in range(20)))
            for j in range(20)
        ]
        ix = sorted(range(20), key=w.__getitem__, reverse=True)
        assert all(w[i] > w[j] for i, j in itertools.pairwise(ix))
        z = z + restricted(X, odd).eig() + restricted(X, mixed).eig()
        assert len(z) == 80
        assert all(abs(u - v) > 0 for u, v in itertools.combinations(z, 2))
        coeff = [
            [
                V[y, j]
                * u[j, 0]
                / (arb(2).sqrt() * sum(abs(V[i, j]) ** 2 for i in range(20)))
                for j in range(20)
            ]
            for y in range(20)
        ]
        modes = []
        h = ix[0]
        for r, k in enumerate([ix[1], ix[4]]):
            omega = (z[k] / z[h]).arg()
            assert abs(omega - arb(float(f[r]))) < arb("1.2e-6")
            pairs = [
                abs((a / b).arg() - omega)
                for i, a in enumerate(z)
                for j, b in enumerate(z)
                if (i, j) != (k, h)
            ]
            away = min(q.lower() for q in pairs)
            assert away > arb(".00047") and max(pairs) < arb(5)
            old = [
                sum(
                    row[k] * row[h].conjugate()
                    for row, take in zip(coeff, question, strict=True)
                    if take
                )
                for question in old_detectors(small_words)
            ]
            lines = [old[index] / gain for index, gain in TARGET] + old
            ratio = z[k] / z[h]
            selector = acb(0, -arb(float(f[r]))).exp() * ratio
            response = ((1 - selector**M) / (M * (1 - selector))) ** P
            assert abs(response) > arb(".97")
            residual = []
            for idx, lag in enumerate([*range(COUNT + 1), ALIAS]):
                for j, line in enumerate(lines):
                    val = forecast[idx, j, r]
                    residual.append(
                        abs(
                            acb(float(val.real), float(val.imag))
                            - response * line * ratio**lag
                        ).upper()
                    )
            assert max(residual) < arb("1e-8")
            modes.append(
                {
                    "angle": float(omega),
                    "rounded_to_signal_bound": float(max(residual)),
                    "min_signal": float(
                        min(abs(line * response).lower() for line in lines)
                    ),
                    "separation": float(away),
                    "sector_weights": [float(w[h] / 6), float(w[k] / 6)],
                }
            )
        margins = []
        for n in range(1, HORIZON):
            m = max((n * arb(float(fr))).cos().acos().lower() for fr in f)
            margins.append(m)
        assert min(margins) > arb(".0307")
        d = [(ALIAS * arb(float(fr))).cos().acos() for fr in f]
        assert d[0] < arb(".00007") and d[1] > arb(".35")
        return {
            "modes": modes,
            "spectral_rank": len(z),
            "minimum_separation": float(min(margins)),
            "alias_marker_offsets": [float(k) for k in d],
        }


ALIAS = 6943
HORIZON = 8192
SIGNS = ("A_W", "A_2", "E_W", "E_3", "joint", "A_3")
SHOTS = 2**48
EPS = 7e-7
ROOT = 741923
TARGET = [(0, 6), (0, -18), (1, 6), (1, -18), (2, 18), (0, -18)]
OLD = ("A_W", "E_W", "W_BC")


def detectors(W):
    weak = W >= 4
    at_bc = weak[:, 1] & weak[:, 2]
    return np.array(
        [
            weak[:, 0],
            W[:, 0] == 2,
            weak[:, 4],
            W[:, 4] == 3,
            at_bc & (W[:, 4] == 1),
            W[:, 0] == 3,
        ],
        dtype=float,
    )


def old_detectors(S):
    weak = S >= 4
    return np.array([weak[:, 0], weak[:, 4], weak[:, 1] & weak[:, 2]], dtype=float)


def gate(theta):
    # Positive delays. Calculate the exact polynomial by repeated prefix sums.
    q = np.ones(1, dtype=np.longdouble)
    for _ in range(P):
        z = np.cumsum(np.pad(q, (M, M - 1)), dtype=np.longdouble)
        q = (z[M:] - z[:-M]) / M
    assert len(q) == N and min(q) > -1e-17
    q = np.abs(q) / np.abs(q).sum()
    return np.asarray(q, float) * np.exp(-1j * theta * np.arange(N))


def observations(a, f):
    """Endpoint copies and a separate joint test. No spectral data or order filters."""
    _, _, W, x, R, _, S, b, U, _ = a
    m = detectors(W)
    e = old_detectors(S)
    n = COUNT
    p = np.empty((N + ALIAS, len(SIGNS) + len(OLD)))
    full = csr_matrix(R)
    early = []
    counts = 0
    while counts < len(p):
        if counts <= n:
            early.append(abs(x) ** 2)
        p[counts, : len(m)] = m @ (abs(x) ** 2)
        p[counts, len(m) :] = e @ (abs(b) ** 2)
        x = full @ x
        b = U @ b
        counts += 1
    assert max(abs(np.linalg.norm(x) - 1), abs(np.linalg.norm(b) - 1)) < 1e-9
    weight = np.array([gate(theta) for theta in f])
    forecast = np.array([(weight @ p[k : k + N]).T for k in [*range(n + 1), ALIAS]])
    # Independent quadrature arms. Sample the marginal binomials after
    # randomising the delays on separate fresh trials at each appointment.
    forecast = np.rint(forecast * 10**10) / 10**10
    rate = (1 + np.stack([forecast.real, forecast.imag], axis=-1)) / 2
    rng = np.random.default_rng(ROOT)
    hits = rng.binomial(SHOTS, rate)
    names = {}
    panels = {}
    for j, name in enumerate(SIGNS):
        labels = rng.choice(9000, n, replace=False) + 1000
        names[name] = list(map(int, labels))
        reports = {str(k): v.tolist() for k, v in zip(labels, hits[:n, j], strict=True)}
        panels[name] = {
            "origin": str(labels[0]),
            "records": dict(sorted(reports.items())),
        }
    return (
        panels,
        names,
        hits[0, len(SIGNS) :],
        hits[-2, 3],
        hits[-1, : len(SIGNS)],
        np.array(early),
        forecast,
    )


def complex_mark(count):
    x, y = np.asarray(count).T
    return 2 * x / SHOTS - 1 + 1j * (2 * y / SHOTS - 1)


def decode(panel, f, span):
    ref = complex_mark(panel["records"][panel["origin"]])
    if min(abs(ref)) < 0.0006:
        raise ValueError("Silent clock")
    stamps = {}
    grid = np.outer(np.arange(HORIZON), f)
    for tag, row in panel["records"].items():
        z = complex_mark(row)
        if min(abs(z)) < 0.0006:
            raise ValueError("Silent clock")
        wrapped = np.angle(z / ref)
        r = np.arcsin(EPS / abs(ref)) + np.arcsin(EPS / abs(z))
        d = abs((grid - wrapped + pi) % (2 * pi) - pi)
        compatible = d <= r + np.arange(HORIZON)[:, None] * 1.2e-6
        eligible = np.flatnonzero(compatible.all(axis=1))
        if len(eligible) != 1:
            raise ValueError("Clock branch")
        n = int(eligible[0])
        angle = float(wrapped[0] + 2 * pi * np.rint((n * f[0] - wrapped[0]) / (2 * pi)))
        e = float(r[0])
        stamps[tag] = {
            "angle": angle,
            "phase_error": e,
            "return": n,
            "interval": [0.0, 0.0]
            if tag == panel["origin"]
            else [max(0, (angle - e) / span[1]), (angle + e) / span[0]],
            "one_line_candidates": int(compatible[:, 0].sum()),
        }
    return stamps


def ratios(panels, old):

    ratios = {}
    for name, (old_id, gain) in zip(SIGNS, TARGET, strict=True):
        panel = panels[name]
        obs = complex_mark(panel["records"][panel["origin"]])
        ref = complex_mark(old[old_id])
        residual = max(abs(obs - ref / gain))
        assert residual < 2 * EPS
        ratios[name] = {
            "old": OLD[old_id],
            "divisor": gain,
            "reference_abs": abs(ref).tolist(),
            "gain": abs(obs).tolist(),
            "residual": float(residual),
        }
    return ratios


def joint_prediction(panels, old):
    # Key only by the two measured complex signs; the joint tags stay hidden.
    data = panels["joint"]["records"]
    measured = {tag: complex_mark(value) for tag, value in data.items()}
    old_joint = complex_mark(old[2]) / 18
    rows = {}
    for site in ("A_2", "E_3"):
        panel = panels[site]
        release = complex_mark(panel["records"][panel["origin"]])

        fits = {}
        for tag, local in panel["records"].items():
            z = complex_mark(local)
            ph = z / release
            pred = old_joint * ph / abs(ph)
            gaps = sorted(
                (float(max(abs(pred - value))), label)
                for label, value in measured.items()
            )
            fits[tag] = (gaps[0][1], gaps[0][0], gaps[1][0])
        wrong = min(c for _, _, c in fits.values())
        err = max(b for _, b, _ in fits.values())
        bound = EPS + EPS / 18 + float(max(abs(old_joint))) * 0.00234
        assert err < bound < wrong
        rows[site] = {
            "maximum": err,
            "bound": bound,
            "nearest_alternative": wrong,
            "identified_joint_reports": {k: row[0] for k, row in fits.items()},
        }
    return rows


def paired(words):
    pairs = []
    for w in words:
        p = "".join(h for h, l in zip("ABCDE", w, strict=True) if l >= 4)
        t = "".join(h for h, l in zip("ABCDE", w, strict=True) if l in (2, 3))
        pairs.append(p + t)
    labels = sorted(set(pairs))
    group = np.array([[int(i == j) for i in pairs] for j in labels])
    assert len(labels) == 30 and (group.sum(axis=1) == 4).all()
    return labels, group


def verify(a, stamps, names, early):
    _, s, W, x, _, _, _, _, _, _ = a
    labels, group = paired(W)
    paired_rates = early @ group.T
    rates = {}
    for name in SIGNS:
        points = [stamps[name][str(k)]["return"] for k in names[name]]
        assert points == list(range(COUNT))
        rates[name] = points
    # Predict from one local timing record. Verify against held joint words
    # generated separately by native gates with no spectral reconstruction.
    estimate = []
    for n in rates["A_2"]:
        estimate.append(abs(s.evolve(3 * n, x)) ** 2)
    error = abs(estimate - early[:-1]).max()
    assert error < 1e-11
    joint = labels.index("BCAD")
    moved = np.max(abs(np.diff(paired_rates[:, joint])))
    merged = np.sum(
        paired_rates[:, [i for i, k in enumerate(labels) if k[:2] == "BC"]], axis=1
    )
    other = np.sum(
        paired_rates[:, [i for i, k in enumerate(labels) if k[2:] == "AD"]], axis=1
    )
    lift = paired_rates[:, joint] - merged * other
    wrong = np.max(abs(paired_rates[:-1] - paired_rates[1:]), axis=1)
    return {
        "labels": labels,
        "pair_probabilities": np.round(paired_rates, 11).tolist(),
        "max_ordered_error": float(error),
        "weak_BC": merged.tolist(),
        "second_AD": other.tolist(),
        "joint_excess": lift.tolist(),
        "wrong_time_misses": wrong.tolist(),
        "BCAD_change": float(moved),
    }


@lru_cache(maxsize=1)
def trial():
    a = apparatus()
    source = a[0]
    raw = drift.beat.make()
    cal = raw["panels"][0]["calibration"]
    f = [cal["beat"], float(np.angle(np.exp(1j * (cal["lines"][4] - cal["lines"][0]))))]
    span = cal["modular_gap"]
    panels, names, old, late, challenge, early, forecast = observations(a, f)
    proof = certify(a, f, forecast)
    stamps = {k: decode(v, f, span) for k, v in panels.items()}
    evidence = ratios(panels, old)
    intervals = [
        [
            max(stamps[k][str(ids[j])]["interval"][0] for k, ids in names.items()),
            min(stamps[k][str(ids[j])]["interval"][1] for k, ids in names.items()),
        ]
        for j in range(COUNT)
    ]
    assert all(i <= j for i, j in intervals)
    assert all(x[1] < y[0] for x, y in itertools.pairwise(intervals))
    delayed = dict(panels["E_3"])
    delayed["records"] = {**delayed["records"], "hold": late.tolist()}
    final = decode(delayed, f, span)["hold"]
    assert final["return"] == COUNT and final["interval"][0] > intervals[-1][1]
    folds = {}
    for (name, panel), far in zip(panels.items(), challenge, strict=True):
        test = {
            **panel,
            "records": {
                panel["origin"]: panel["records"][panel["origin"]],
                "far": far.tolist(),
            },
        }
        result = decode(test, f, span)["far"]
        assert result["return"] == ALIAS and result["one_line_candidates"] > 1
        folds[name] = {"sample": far.tolist(), "decoded": result}
    coincidence = verify(a, stamps, names, early)
    matches = joint_prediction(panels, old)
    for site, summary in matches.items():
        mapped = [summary["identified_joint_reports"][str(k)] for k in names[site]]
        assert [int(t) for t in mapped] == names["joint"]
        summary["identified_joint_reports"] = mapped
    coincidence["phase_matches"] = matches
    one_sided = (
        4
        * 2
        * ((COUNT + 1) * len(SIGNS) + len(OLD) + 1)
        * exp(-SHOTS * (EPS - 1e-8) ** 2 / 4)
    )
    leakage = sqrt(120) / (M * np.sin(0.00046 / 2)) ** P
    assert leakage < 1e-8
    return {
        "source": {
            k: source[k]
            for k in ["release", "run", "manifest_sha256", "guide", "contacts", "seed"]
        },
        "calibration": drift.beat.digest(drift.beat.INPUT),
        "opening": drift.beat.digest(drift.beat.HERE / "opening.json"),
        "scope": "Calculated probability follow-up from the registered strict release with spectator colours 2,3,1. Independent randomized local counts. Horizon below 8192 turns and signed reference.",
        "angles": f,
        "alias_challenge": folds,
        "search_length": HORIZON,
        "gap": span,
        "proof": proof,
        "max_delay": N - 1,
        "weights": [M, P],
        "shots_per_arm": SHOTS,
        "simultaneous_failure_bound": one_sided,
        "leakage": float(leakage),
        "panels": panels,
        "old_counts": old.tolist(),
        "gains": evidence,
        "stamps": stamps,
        "ordered_private_identifiers": names,
        "consensus": intervals,
        "extra_E3": {"late": late.tolist(), "result": final},
        "held": coincidence,
        "difference_gain": float(np.max(abs(forecast[:, 1] - forecast[:, 5]))),
        "prompt_colour_contrast": float(
            np.max(abs(early @ (detectors(a[2])[1] - detectors(a[2])[5])))
        ),
        "word_digest": sha256(
            np.rint(early * 1e10).astype("<i8").tobytes()
        ).hexdigest(),
    }


if __name__ == "__main__":
    print(json.dumps(trial(), indent=1, allow_nan=False))
