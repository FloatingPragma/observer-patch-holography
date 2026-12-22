"""Physical cut probes and independent radar on the native heralded source."""

import argparse
import hashlib
import itertools
import json
import math
import sys
from pathlib import Path
from importlib import import_module

import numpy as np
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
RER = HERE.parents[5]
sys.path.insert(0, str(RER))
law = import_module("model.candidate_laws.mamenas_visser.candidate")
carrier = import_module("model.executable_model.carrier")

EYE = np.eye(6)
TRIPLET = EYE[:3]
LABELS = [(a, b) for a in range(3) for b in range(3) if a != b]
LINKS = ((0, 10), (1, 8))
N = 2**27
CAL = 2**23
RANGES = 2**19
ALPHA = (
    0.01 / 1024
)  # Raw binomial and negative-binomial interval family, <1024 members.
EPS = 0.125
HW = np.array([1, 4, 6, 4, 1], dtype=float) / 16
DIRECTIONS = law.port_vectors()[0].copy()
DIRECTIONS /= np.linalg.norm(DIRECTIONS, axis=1)[:, None]


def density(u):
    return np.outer(u, u)


def prob(x):
    return float(np.clip(x, 0, 1))


def ci(k, n):
    return (
        0.0 if k == 0 else beta.ppf(ALPHA / 2, k, n - k + 1),
        1.0 if k == n else beta.ppf(1 - ALPHA / 2, k + 1, n - k),
    )


def divided(interval, scale):
    values = [v / s for v in interval for s in scale]
    return [min(values), max(values)]


def source(rng, t, n):
    initial = rng.multinomial(n, np.ones(9) / 9).reshape(3, 3)
    negative = np.zeros((3, 3), int)
    retained = []
    words = []
    for a, b in LABELS:
        q = (1 - law.probability(density(TRIPLET[a]), density(TRIPLET[b]))) / 2
        negative[a, b] = rng.binomial(initial[a, b], q)
        thinning = 1 if t == 0 else 0.5 - t if (b - a) % 3 == 1 else 0.5 + t
        count = rng.binomial(negative[a, b], thinning)
        retained.append(count)
        # Negative herald actuated, four more independent fair decisions.
        words.append(rng.multinomial(count, HW))
    return np.array(words), dict(
        initial=initial.tolist(),
        negative=negative.tolist(),
        retained=retained,
        by_label_and_active_followups=words,
    )


def prepared():
    active = law.seam_kraus((0, 1), math.sqrt(2))
    turn = active[0][:3, :3].real
    rotating = []
    stocks = []
    for h in range(5):
        frame = np.linalg.matrix_power(turn, 1 + h)
        vectors = np.pad(frame.T, ((0, 0), (0, 3)))
        material = []
        for a in range(3):
            rho = density(TRIPLET[a])
            for _ in range(1 + h):
                rho = law.channel(active, rho)
            np.testing.assert_allclose(rho, density(vectors[a]), rtol=0, atol=3e-14)
            material.append(rho)
        rotating.append(vectors)
        stocks.append(material)
    return np.array(rotating), np.array(stocks)


def readout(edge, u, stock):
    pure = density(u)
    pminus = prob((1 - law.probability(stock, pure)) / 2)
    delivered = law.channel(law.seam_kraus(edge, math.sqrt(2)), pure)
    click_given_active = prob(law.probability(delivered, EYE - pure))
    idle = law.channel(law.seam_kraus(edge, 0.0), pure)
    assert abs(law.probability(idle, EYE - pure)) < 1e-13
    return pminus, click_given_active


def joint_counts(rng, size, activation, visibility):
    proba = np.outer(
        [1 - activation[0], activation[0]], [1 - activation[1], activation[1]]
    )
    marked = rng.multinomial(size, proba.ravel() / proba.sum())
    rows = np.zeros((4, 4), int)
    for marks, n in enumerate(marked):
        a = (marks // 2) * visibility[0]
        b = (marks % 2) * visibility[1]
        q = np.outer([1 - a, a], [1 - b, b]).ravel()
        rows[marks] = rng.multinomial(n, q / q.sum())
    return rows


def angle_moments():
    fourth = (
        np.einsum("ni,nj,nk,nl->ijkl", DIRECTIONS, DIRECTIONS, DIRECTIONS, DIRECTIONS)
        / 12
    )
    target = np.zeros_like(fourth)
    for a, b, c, d in np.ndindex(3, 3, 3, 3):
        target[a, b, c, d] = (
            (a == b and c == d) + (a == c and b == d) + (a == d and b == c)
        ) / 15
    np.testing.assert_allclose(fourth, target, atol=3e-16, rtol=0)
    np.testing.assert_allclose(
        DIRECTIONS.T @ DIRECTIONS / 12, np.eye(3) / 3, atol=3e-16, rtol=0
    )


def cut_survey(rng):
    angle_moments()
    carried, stocks = prepared()
    families = [("xy", 0, 1), ("yx", 1, 0)]
    families += [(f"port_axis_{i}", i, None) for i in range(12)]
    xi = {}
    gains = {}
    for name, i, j in families:
        local = []
        calibrated = []
        for h in range(5):
            pair = (
                [np.r_[DIRECTIONS[i], np.zeros(3)]] * 2
                if j is None
                else [carried[h, i], carried[h, j]]
            )
            sources = []
            gain = []
            for k, (edge, u) in enumerate(zip(LINKS, pair)):
                # Ordinary calibration uses a fresh orthogonal resident at each port.
                axis = TRIPLET[np.argmin(abs(TRIPLET @ u))]
                other = axis - (axis @ u) * u
                other /= np.linalg.norm(other)
                p, vis = readout(edge, u, density(other))
                np.testing.assert_allclose(p, 0.5, rtol=0, atol=2e-15)
                active = rng.binomial(CAL, p)
                yes = rng.binomial(active, vis)
                aligned_p, _ = readout(edge, u, density(u))
                aligned = rng.binomial(CAL, aligned_p * vis)
                assert aligned == 0
                gain.append(
                    dict(
                        active=active,
                        yes=yes,
                        aligned_yes=aligned,
                        shots=CAL,
                        exact=p * vis,
                        interval=ci(yes, CAL),
                    )
                )
                sources.append([readout(edge, u, stocks[h, a]) for a in range(3)])
            local.append(sources)
            calibrated.append(gain)
        xi[name] = np.array(local)
        gains[name] = calibrated
    out = {}
    armreads = {}
    pinch_rng = np.random.default_rng(260429)
    for t in (-EPS, 0.0, EPS):
        bins, src = source(rng, t, N)
        lam = np.array(
            [(0.5 - t if (b - a) % 3 == 1 else 0.5 + t) / 3 for a, b in LABELS]
        )
        surveys = {}
        for name, i, j in families:
            read = np.zeros((4, 4), int)
            truth = [0.0, 0.0]
            for h, w in enumerate(HW):
                for idx, (a, b) in enumerate(LABELS):
                    spec = xi[name][h, [0, 1], [a, b]]
                    read += joint_counts(rng, bins[idx, h], spec[:, 0], spec[:, 1])
                    truth[0] += w * lam[idx] * np.prod(spec[:, 0])
                    truth[1] += w * lam[idx] * np.prod(spec)
            total = read.sum()
            gain = gains[name]
            gain_int = [
                sum(
                    w * line[0]["interval"][k] * line[1]["interval"][k]
                    for w, line in zip(HW, gain)
                )
                for k in (0, 1)
            ]
            effective = sum(
                w * line[0]["exact"] * line[1]["exact"] for w, line in zip(HW, gain)
            )
            measured = sum(
                w * (line[0]["yes"] / CAL) * (line[1]["yes"] / CAL)
                for w, line in zip(HW, gain)
            )
            spin = int(read[:, 3].sum())
            mark = int(read[3].sum())
            surveys[name] = dict(
                booking_rows_spin_columns=read,
                marks=mark,
                spin=spin,
                exact_joint_mark=truth[0],
                exact_joint_spin=truth[1],
                gain=effective,
                measured_gain=measured,
                gain_interval=gain_int,
                normalized_spin=spin / total / measured,
                normalized_interval=divided(ci(spin, total), gain_int),
                spin_interval=ci(spin, total),
                mark_interval=ci(mark, total),
                total=int(total),
            )
        a = [surveys[name] for name, _, j in families if j is None]
        np.testing.assert_allclose(
            np.mean([v["exact_joint_mark"] for v in a]), 0.1, atol=2e-15
        )
        np.testing.assert_allclose(
            np.mean([v["exact_joint_spin"] / v["gain"] for v in a]), 0.4, atol=2e-14
        )
        out[str(t)] = dict(
            source=src,
            surveys=surveys,
            common_axis_mean_mark=float(np.mean([v["marks"] / v["total"] for v in a])),
            common_axis_mean_external_aperture=float(
                np.mean([v["normalized_spin"] for v in a])
            ),
            external_aperture_interval=np.mean(
                [v["normalized_interval"] for v in a], axis=0
            ),
        )
        # Intervene on the two external actuators only. Source and SWAP electronics stay live.
        parked = np.zeros((4, 4), int)
        for h in range(5):
            for idx, (a, b) in enumerate(LABELS):
                spec = xi["xy"][h, [0, 1], [a, b]]
                for k, (edge, axis) in enumerate(zip(LINKS, (0, 1))):
                    prep = density(carried[h, axis])
                    idle = law.channel(law.seam_kraus(edge, 0.0), prep)
                    assert abs(law.probability(idle, EYE - prep)) < 1e-13
                parked += joint_counts(pinch_rng, bins[idx, h], spec[:, 0], (0.0, 0.0))
        assert parked[:, 1:].sum() == 0
        out[str(t)]["pinched_xy_booking_rows_spin_columns"] = parked
        armreads[t] = surveys
    slopes = {}
    for name in ("xy", "yx"):
        hi, lo = [armreads[t][name] for t in (EPS, -EPS)]
        estimate = (
            -(hi["normalized_spin"] - lo["normalized_spin"]) * math.log(3) / (2 * EPS)
        )
        raw = [
            hi["spin_interval"][0] - lo["spin_interval"][1],
            hi["spin_interval"][1] - lo["spin_interval"][0],
        ]
        band = [
            -x * math.log(3) / (2 * EPS)
            for x in reversed(divided(raw, hi["gain_interval"]))
        ]
        exact = (
            -(hi["exact_joint_spin"] - lo["exact_joint_spin"])
            / hi["gain"]
            * math.log(3)
            / (2 * EPS)
        )
        expected = math.log(3) / 3 * (1 if name == "xy" else -1)
        np.testing.assert_allclose(exact, expected, atol=4e-14)
        assert band[0] < expected < band[1]
        slopes[name] = dict(
            exact=exact, from_external_spin=estimate, simultaneous_99=band
        )
    return dict(ordinary_calibrations=gains, sources=out, entropy_slopes=slopes)


def tri_area(sides):
    a, b, c = sorted(sides)
    assert c * c < a * a + b * b
    return 0.25 * math.sqrt((a + b + c) * (-a + b + c) * (a - b + c) * (a + b - c))


def edge_stocks(edge, orientation, spectator_control=False, h=0):
    prepared = []
    for v in edge:
        if v < 2:
            turn = law.seam_kraus((0, 1), math.sqrt(2))[0][:3, :3].real
            vec = np.linalg.matrix_power(turn, 1 + h) @ TRIPLET[orientation[v], :3]
            prepared.append(np.r_[vec, np.zeros(3)])
        else:
            u = DIRECTIONS[v].copy()
            if spectator_control and v == 2:
                u -= u @ DIRECTIONS[3] * DIRECTIONS[3]
                u /= np.linalg.norm(u)
            prepared.append(np.r_[np.zeros(3), u])
    return [density(v) for v in prepared]


def return_law(edge, orientation, control=False, h=0):
    left, right = edge_stocks(edge, orientation, control, h)
    rate = (1 - law.probability(left, right)) / 2
    for setting in (0.0, math.sqrt(2), math.sqrt(2), 0.0):
        channel = law.seam_kraus(edge, setting)
        left, right = law.channel(channel, left), law.channel(channel, right)
        assert abs((1 - law.probability(left, right)) / 2 - rate) < 1.0e-14
    return rate


def timed(rng, p, full=True):
    n = RANGES if full else RANGES // 8
    # A local clock ticks at rate 1/2; a gated link mark arrives at rate p.
    ps = p / (p + 0.5)
    y = rng.negative_binomial(2, ps, n)
    k = int(y.sum())
    lo = beta.ppf(ALPHA / 2, 2 * n, k + 1)
    hi = beta.ppf(1 - ALPHA / 2, 2 * n, k)
    return dict(
        trials=n,
        ticks=k,
        hist=np.bincount(y),
        distance=k / (2 * n),
        distance_interval=[(1 - hi) / hi, (1 - lo) / lo],
        exact_distance=0.5 / p,
    )


def radar_survey(rng):
    board = carrier.cell()
    edges = board.seams
    region = set([5, *board.neighbours[5]])
    boundary = [e for e in edges if (e[0] in region) != (e[1] in region)]
    assert set(LINKS) <= set(boundary)
    panels = {}
    exact = []
    for t in (-EPS, EPS):
        measured = {}
        for e in edges:
            rates = [return_law(e, p, h=h) for p in LABELS for h in range(5)]
            np.testing.assert_allclose(rates, rates[0], rtol=0, atol=1e-15)
            expected = 0.5 if min(e) < 2 else 0.4
            np.testing.assert_allclose(rates[0], expected, rtol=0, atol=1e-15)
            measured[e] = timed(rng, rates[0])
        faces = []
        for triple in board.faces():
            f = [measured[e] for e in itertools.combinations(triple, 2)]
            faces.append(
                dict(
                    vertices=triple,
                    inside=all(v in region for v in triple),
                    exact_area=tri_area([v["exact_distance"] for v in f]),
                    inferred_area=tri_area([v["distance"] for v in f]),
                    area_interval=[
                        tri_area([v["distance_interval"][k] for v in f]) for k in (0, 1)
                    ],
                )
            )
        panels[str(t)] = dict(
            links={f"{a}-{b}": v for (a, b), v in measured.items()},
            faces=faces,
            area=sum(v["inferred_area"] for v in faces),
            cap_area=sum(v["inferred_area"] for v in faces if v["inside"]),
            cap_area_interval=[
                sum(v["area_interval"][k] for v in faces if v["inside"]) for k in (0, 1)
            ],
            area_interval=[sum(v["area_interval"][k] for v in faces) for k in (0, 1)],
        )
        exact.append(sum(v["exact_area"] for v in faces))
    np.testing.assert_allclose(exact[0], exact[1])
    control = timed(rng, return_law((2, 3), LABELS[0], True))
    assert (
        control["distance_interval"][1]
        < panels[str(EPS)]["links"]["2-3"]["distance_interval"][0]
    )
    return dict(
        region=sorted(region),
        cut=boundary,
        faces=len(board.faces()),
        exact_area=exact[0],
        chambers=panels,
        spectator_control_edge_23=control,
    )


def as_json(x):
    if isinstance(x, np.ndarray):
        return as_json(x.tolist())
    if isinstance(x, (list, tuple)):
        return [as_json(v) for v in x]
    if isinstance(x, dict):
        return {k: as_json(v) for k, v in x.items()}
    if isinstance(x, (float, np.floating)):
        return float(f"{x:.11g}")
    if isinstance(x, np.integer):
        return int(x)
    return x


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    seed = 260419
    a, b = np.random.SeedSequence(seed).spawn(2)
    frozen = json.loads((HERE.parent / "heralded-balance.json").read_text())
    assert frozen["support"] == [[16, 16], [16, 48]]
    assert abs(frozen["analytic_connected_entropy_slope"] - math.log(3) / 3) < 1e-11
    items = {
        "seed": seed,
        "pinched_seed": 260429,
        "familywise_risk": 0.01,
        "interval_unit_risk": ALPHA,
        "crossing_seams": LINKS,
        "source_pairs": LABELS,
        "incident_source_sha256": hashlib.sha256(
            (HERE.parent / "heralded-balance.json").read_bytes()
        ).hexdigest(),
        "candidate_sha256": hashlib.sha256(Path(law.__file__).read_bytes()).hexdigest(),
        "external_readers": cut_survey(np.random.default_rng(a)),
        "radar": radar_survey(np.random.default_rng(b)),
    }
    data = as_json(items)
    path = HERE / "receipts.json"
    if args.write:
        path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    elif json.loads(path.read_text()) != data:
        raise ValueError("Fresh acquisition differs from stored receipt")
    print("OW-26 transverse aperture and radar verified.")


if __name__ == "__main__":
    main()
