"""Infer a local restoring term from outward seam readings and count disjoint receivers."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from replay import ARCHIVE, PIN, RUN, RELEASE, digest, require  # noqa: E402


def spatial(p, f, t):
    normalized = [Q(6, K) * v for K, v in zip(p["corners"], t)]
    return sum(
        (
            normalized[f] - normalized[g]
            for i, j in zip(p["left"], p["right"], strict=True)
            if f in (i, j)
            for g in [j if i == f else i]
        ),
        Q(0),
    )


def equation(p, f, sample):
    before, at, after = sample
    t = list(map(Q, at))
    return (spatial(p, f, t), t[f], 2 * t[f] - Q(before[f]) - Q(after[f]))


def solve(first, second):
    s, t, d = first
    r, u, v = second
    det = s * u - r * t
    if not det:
        return None
    return (d * u - v * t) / det, (s * v - r * d) / det


def check_eq(coeffs, row):
    a, mu = coeffs
    s, t, d = row
    require(d == a * s + mu * t, "Unexplained curvature")


def rank(rows):
    if not rows:
        return -1
    if solve(*rows) is not None:
        return 2
    return int(any(s or t for s, t, _ in rows))


def calibrate(p, experiment, name):
    by_face = []
    for f in (0, 1):
        first, second, held = [
            equation(p, f, s) for s in experiment[name][3 * f : 3 * f + 3]
        ]
        coeff = solve(first, second)
        require(
            coeff and first[1] and not second[1] and second[0],
            "Insufficient calibration",
        )
        check_eq(coeff, held)
        require(any(held), "Trivial check")
        by_face.append(coeff)
    require(by_face[0] == by_face[1], "Unequal local laws")
    return by_face[0]


def wavefront(p):
    edges = list(zip(p["left"], p["right"], strict=True))
    fset = {0, 1}

    def deeper(region):
        return region | {
            a for i, j in edges if i in region or j in region for a in (i, j) if a >= 0
        }

    first = deeper(fset)
    x = [int(f == 0) for f in range(len(p["ids"]))]
    for level, region in [(2, first), (3, deeper(first))]:
        if not p["complete"] and level == 3:
            break
        # Leading coefficient of B in the next layer comes solely from
        # neighbours one layer nearer. Derive it without invoking the engine.
        y = [Q(0)] * len(x)
        for i, j in edges:
            if j >= 0:
                y[i] += Q(2, 3 * p["corners"][i]) * x[j]
                y[j] += Q(2, 3 * p["corners"][j]) * x[i]
        for index, (i, j) in enumerate(edges):
            if (level == 2 and i not in fset and i in first) or (
                level == 3 and i not in first and i in region
            ):
                yield index, level, (y[i] - (y[j] if j >= 0 else 0)) / 3
        x = y


def audit_flight(p, r, pair):
    center = {owner for t in p["taps"][: len(pair[-1])] for owner in (t[0], t[3])}

    def disjoint(i):
        u, _, _, v, _, _, fu, fv, _ = p["taps"][i]
        return not fu and not fv and u not in center and v not in center

    expected = {(i, n): str(y) for i, n, y in wavefront(p) if y and disjoint(i)}
    require(
        expected == {(i, n): v for i, n, v in r["remote"]}, "Earliest receiver mismatch"
    )
    if r["sharp"]:
        src, dst, k, yes, no, num = r["sharp"]
        lhs, rgt = p["left"][dst], p["right"][dst]
        i, j = p["left"][src], p["right"][src]
        x, y = p["taps"][src], p["taps"][dst]
        require(
            min(lhs, rgt) >= 0
            and p["e"][src]
            and not p["e"][dst]
            and x[8]
            and not any(y[6:]),
            "Contact types",
        )
        require({x[0], x[3]}.isdisjoint([y[0], y[3]]) and k > 0, "Separated owners")

        def contrast(f):
            return Q(6 * p["e"][src] * ((i == f) - (j == f)), p["corners"][f])

        require(
            Q(yes) - Q(no) == (contrast(rgt) - contrast(lhs)) / 9 != 0,
            "Incorrect isolated response",
        )
    return Counter(t for i, t, v in r["remote"])


def infer(patches, receipts, pairs):
    counts = Counter()
    hits = Counter()
    ranks = defaultdict(Counter)
    summary = []
    coeffs = set()
    faces = set()
    for p, r, pair in zip(patches, receipts, pairs, strict=True):
        a, b, lam, shared, ka, kb, x0, witnesses, edges = pair
        require(p["ids"][:2] == [a, b] and p["corners"][:2] == [ka, kb], "Wrong chart")
        faces.update([a, b])
        coef = calibrate(p, r, "standard")
        ctrl = calibrate(p, r, "slower")
        coeffs.add((coef, ctrl))
        opening = []
        if p["complete"]:
            for f in (0, 1):
                obs = equation(p, f, r["opening"])
                check_eq(coef, obs)
                opening.append(obs)
        quality = rank(opening)
        ranks["active" if x0 else "silent"][str(quality)] += 1
        if quality == 2:
            require(solve(*opening) == coef, "Opening disagrees with calibration")
        alpha, mu = coef
        require([k for k, v in r["shots"]] == [k for x, k in witnesses], "Witness list")
        for (k, seq), (x, _) in zip(r["shots"], witnesses, strict=True):
            hist = list(map(Q, seq))
            require(hist[0] == x and len(hist) == 7, "Projection initial")
            counts["witnesses"] += 1
            counts["changing_witnesses"] += bool(x)
            if not x:
                require(not any(hist), "Signal in blank")
            for i, t in enumerate(hist[1:-1], 1):
                D = 2 * t - hist[i - 1] - hist[i + 1]
                check_eq(coef, (lam * t, t, D))
                # One projected rate has infinitely many scalar explanations.
                check_eq((alpha - Q(1, 9 * lam), mu + Q(1, 9)), (lam * t, t, D))
                counts["projected_checks"] += 1
                if k == 0 and x:
                    require(t != 0, "Zero central projection")
                    require(D / t - alpha * lam == mu, "Projection mismatch")
                    counts["active_checks"] += 1
        remote = audit_flight(p, r, pair)
        for n, num in remote.items():
            hits[f"responses_{n}"] += num
            hits[f"pairs_{n}"] += 1
        hits["both_radii"] += bool(remote[2] and remote[3])
        hits["sharp_receiver"] += bool(r["sharp"])
        hits["active_sharp_receiver"] += bool(x0 and r["sharp"])
        hits["nonzero_strict_input"] += any(t[6] for t in edges)
        far = next(
            (p["taps"][i][:6] + [value] for i, n, value in r["remote"] if n == 3), None
        )
        samples = [*opening, *(equation(p, 0, trial) for trial in r["standard"][:3])]
        summary.append(
            [
                a,
                b,
                quality,
                remote[2],
                remote[3],
                far,
                r["sharp"],
                [list(map(str, row)) for row in samples],
            ]
        )
    require(len(coeffs) == 1, "No common coefficients")
    (a, mu), (slow, mu2) = coeffs.pop()
    require(a > 0 and slow != a, "Rate control did not distinguish")
    counts.update(pairs=len(pairs), faces=len(faces))
    return dict(
        propagation=str(a),
        rest_term=str(mu),
        rate_control=[str(slow), str(mu2)],
        counts=dict(counts),
        rank={key: dict(value) for key, value in ranks.items()},
        flight=dict(hits),
        columns=[
            "face_a",
            "face_b",
            "opening_rank_or_minus_one_if_censored",
            "second_receivers",
            "third_receivers",
            "one_third_tap_and_value",
            "strict_test",
            "comparisons",
        ],
        comparison_columns=["spatial", "turn", "temporal"],
        comparison_rows=[
            "opening_a_if_complete",
            "opening_b_if_complete",
            "pulse_a",
            "closed_neighbourhood_a",
            "external_neighbour",
        ],
        strict_columns=[
            "source_seam_index",
            "receiver_seam_index",
            "other_shot",
            "shot_0_step_1",
            "other_step_1",
            "cone_seams",
        ],
        rows=summary,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument(
        "--collider", type=Path, default=HERE.parents[7] / "large-defect-collider"
    )
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    require(digest(args.archive / RUN / "manifest.json") == PIN, "Unrecognized release")
    spec = json.loads((HERE.parent / "spectrum.json").read_bytes())
    folder = args.collider / "docs/LSS"
    engine = folder / "sphere-field.js"
    require(
        digest(engine) == spec["engine_sha256"]
        and digest(folder / "electric-field.js")
        == "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6",
        "Changed integrator",
    )
    pairs = HERE.parent / "pairs.json"
    require(
        digest(pairs) == spec["pairs_sha256"] and spec["manifest_sha256"] == PIN,
        "Changed source",
    )
    data = gzip.decompress((HERE / "patches.json.gz").read_bytes())
    readings = subprocess.check_output(["node", HERE / "acquire.mjs", engine.resolve()])
    path = HERE / "records.json.gz"
    if args.verify:
        require(gzip.decompress(path.read_bytes()) == readings, "Acquisition")
    else:
        path.write_bytes(gzip.compress(readings, mtime=0))
    out = infer(json.loads(data), json.loads(readings), json.loads(pairs.read_bytes()))
    out.update(
        schema="oph.observer-census.rest-test.v1",
        release=RELEASE,
        run=RUN,
        manifest_sha256=PIN,
        pairs_sha256=digest(pairs),
        engine_sha256=digest(engine),
        patches_uncompressed_sha256=sha256(data).hexdigest(),
        records_uncompressed_sha256=sha256(readings).hexdigest(),
    )
    print({k: v for k, v in out.items() if k != "rows"})
    raw = json.dumps(out, sort_keys=True, separators=(",", ":")) + "\n"
    path = HERE / "readings.json"
    if args.verify:
        require(path.read_text() == raw, "Different summary")
    else:
        path.write_text(raw)


if __name__ == "__main__":
    main()
