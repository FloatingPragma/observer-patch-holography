"""Finite charged C3 experiment. Only the last scoring step uses the OW targets."""

from __future__ import annotations

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
STEP, ACTION = F(1, 3), 18
N = 3


def dot(a, b):
    return sum(int(x) * int(y) for x, y in zip(a, b, strict=True))


def echo(a, b, e, h=STEP):
    # Apply the electric shear on either side of a loop translation. The
    # magnetic factor is a function of fluxes and commutes with that loop.
    def electric(x):
        return -h * dot(x, x) / (2 * ACTION)

    def fringe(x):
        return electric(x) - electric(x + b)

    phase = fringe(e + a) - fringe(e)
    assert phase == h * dot(a, b) / ACTION
    return phase


def ramsey(a, b, e, phase):
    """Independently integrate a forward-only fringe on a fresh Gaussian.

    Use the electric coordinate along the receiver shift. Orthogonal
    coordinates factor out. The shift is divergence free on the full chart.
    """
    length = math.sqrt(dot(b, b))
    sigma = math.sqrt(ACTION)
    c = float(STEP / ACTION)
    x, w = np.polynomial.hermite.hermgauss(64)

    def fringe(centre):
        t = centre - length / 2 + math.sqrt(2) * sigma * x
        z = np.exp(0.5j * c * ((t + length) ** 2 - t**2))
        return (w @ z) * math.exp(-((length / sigma) ** 2) / 8) / math.sqrt(math.pi)

    blank, mark = [fringe(dot(v, b) / length) for v in (e, e + a)]
    assert abs(blank) > 0.1
    assert abs(mark / blank - np.exp(1j * float(phase))) < 2e-13

    def signs(z):
        return [(1 + z.real) / 2, (1 + z.imag) / 2]

    return dict(
        blank_plus=signs(blank),
        marked_plus=signs(mark),
        visibility=abs(blank),
        phase=float(np.angle(mark / blank)),
    )


def delivered(data, charge):
    """Compile the material permutation and check *every* field word."""
    records = data["checks"][charge]
    links = [tuple(t) for t in data["links"]]
    q = [0, 1, 1, 1, 0, -3, -3]

    def run(rec, name):
        stocks, field = list(rec["stocks"]), list(rec["field"])
        for i, j in data["words"][name]:
            k = links.index((i, j))
            field[k] += q[stocks[j]] - q[stocks[i]]
            stocks[i], stocks[j] = stocks[j], stocks[i]
        return {"stocks": stocks, "field": field}

    first = [r["base"] for r in records]
    second = [run(r, "deliver") for r in first]

    def matrix(words, name):
        R = np.eye(N)[:, [words.index(run(r, name)) for r in words]]
        assert np.array_equal(R @ R @ R, np.eye(N))
        assert np.trace(R) == 0
        return R

    for r, out in zip(records, second[1:] + second[:1], strict=True):
        assert r["after_cycle_and_delivery"] == out
    source = matrix(first, "cycle")
    receiver = matrix(second, "receiver_cycle")
    assert np.array_equal(source, receiver)
    return source, receiver, first, second


def close(x, y):
    assert np.allclose(x, y, rtol=0, atol=2e-13)


def detector(R, phase, p_idle=0.5, source_sign=1):
    """All output ports, including rejections, from a norm-preserving map."""
    omega = np.exp(2j * np.pi / N)
    tags = omega ** (-np.outer(np.arange(N), np.arange(N))) / np.sqrt(N)
    close(tags.conj().T @ tags, np.eye(N))
    close(R @ tags, tags * (omega ** np.arange(N)))
    z = np.exp(1j * float(phase))
    move = source_sign * math.sqrt((1 - p_idle) / 2)
    arms = [math.sqrt(p_idle) * np.eye(N), move * z * R, move * z.conjugate() * R.T]
    outputs = [sum(w * a for w, a in zip(row, arms, strict=True)) for row in tags]
    close(sum(o.conj().T @ o for o in outputs), np.eye(N))
    probabilities = []
    for o in outputs:
        amplitude = tags.conj().T @ o @ tags
        close(amplitude, np.diag(amplitude.diagonal()))
        probabilities.append(abs(amplitude.diagonal()) ** 2)
    probs = np.array(probabilities).T
    close(probs.sum(axis=1), 1)
    close(np.linalg.norm(outputs[0] @ outputs[0] @ tags, axis=0) ** 2, probs[:, 0] ** 2)
    return tags, probs


def fields(words, tags):
    """The unprobed carrier, with no energy paid conditionally on a click."""
    columns = np.array([w["field"] for w in words])
    costs = (columns**2).sum(axis=1)
    weights = abs(tags) ** 2
    close(weights, 1 / N)
    close(costs @ weights, costs.mean())
    # Born distributions of the entire signed electric record also agree.
    assert len(set(costs.tolist())) > 1
    assert len({tuple(v) for v in columns}) == 3
    # Actual endpoint exchange comparisons in the common tree frame.
    H = np.diag(costs / 36)
    odd = []
    for i, j in [(0, 1), (1, 2), (0, 2)]:
        S = np.eye(N)
        S[:, [i, j]] = S[:, [j, i]]
        H += (np.eye(N) - S) / 2
        odd.append(np.linalg.norm((np.eye(N) - S) @ tags / 2, axis=0) ** 2)
    close(odd, [[0, 0.5, 0.5]] * 3)
    transformed = H @ tags
    means = np.sum(tags.conj() * transformed, axis=0).real
    descent = tags * means - transformed
    variances = np.sum(abs(descent) ** 2, axis=0)
    close(variances, (costs / 36).var())
    perturbed = tags + 0.001 * descent
    perturbed /= np.linalg.norm(perturbed, axis=0)
    changed = np.sum(perturbed.conj() * (H @ perturbed), axis=0).real - means
    assert np.all(changed < 0)
    return dict(
        work_mean=means.tolist(),
        work_variance=variances.tolist(),
        downhill_change=changed.tolist(),
        raw_squares_by_location=costs.tolist(),
        mean_work_per_tag=[str(F(int(sum(costs)), 36 * N))] * N,
        odd_sum_by_tag=np.sum(odd, axis=0).tolist(),
        location_probabilities_by_tag=weights.T.tolist(),
    )


def launch_test(data, tags, first, second, p):
    # Deliveries pair disjoint addresses. On this six-word span the three
    # commuting swaps never act on two occupied endpoints at once.
    six = first + second
    n = len(six)
    H = np.zeros((n, n))
    for u, v in data["words"]["deliver"]:
        link = data["links"].index([u, v])
        outs = []
        for row in six:
            a, b = list(row["stocks"]), list(row["field"])
            assert {a[u], a[v]} <= {0, 5}
            b[link] += 3 * ((a[u] == 5) - (a[v] == 5))
            a[u], a[v] = a[v], a[u]
            outs.append(six.index({"stocks": a, "field": b}))
        H += (np.eye(n) - np.eye(n)[:, outs]) / 2
    observations = []
    for t in (0, np.pi / 6, np.pi / 3, np.pi / 2):
        packet = np.vstack((tags, np.exp(1j * t) * tags)) / np.sqrt(2)
        gains = np.diag(packet.conj().T @ H @ packet).real
        close(gains, (1 - math.cos(t)) / 2)
        observations.append(gains.tolist())
    # Independently restrict the actual six-word meter to each fixed tag.
    # In a deliberately loaded control the bright port operates a unit
    # calibrated meter. The dark ports have zero price and are retained.
    ledger = np.diag([dot(w["field"], w["field"]) / 36 for w in six])
    internal = (N * np.eye(N) - np.ones((N, N))) / 2
    unloaded = H + ledger + np.kron(np.eye(2), internal)
    attached = H + np.kron(np.eye(2), (tags * p) @ tags.conj().T)
    ordinary, loaded = [], []
    for v in tags.T:
        embedding = np.kron(np.eye(2), v[:, None])
        ordinary.append(
            float(np.linalg.eigvalsh(embedding.conj().T @ unloaded @ embedding)[0])
        )
        loaded.append(
            float(np.linalg.eigvalsh(embedding.conj().T @ attached @ embedding)[0])
        )
    close(ordinary, (115 - 3 * math.sqrt(145)) / 72 + np.array([0, 1.5, 1.5]))
    close(loaded, p)
    return dict(
        transfer_work=observations,
        fixed_tag_minima=ordinary,
        bright_port_meter_minima=loaded,
    )


def bounds(phase):
    """Rational enclosures. No fitted ratio enters the bright-port prediction."""
    t = abs(phase)
    assert 0 < t < 1

    def trig(j):
        p = sum(
            (-1) ** k * t ** (2 * k + j) / math.factorial(2 * k + j) for k in range(9)
        )
        return p - t ** (18 + j) / math.factorial(18 + j), p

    def root(i):
        v = math.isqrt(i * 10**40)
        return F(v, 10**20), F(v + 1, 10**20)

    (c, C), (s, S), (r, R), (u, U) = trig(0), trig(1), root(2), root(6)
    amplitudes = [
        (1 - (R * C + U * S) / 2, 1 - (r * c + u * s) / 2),
        (1 - (R * C - u * s) / 2, 1 - (r * c - U * S) / 2),
        (1 + r * c, 1 + R * C),
    ]
    assert 0 < amplitudes[0][0]
    assert all(
        a < b and b < d and d < e for (a, b), (d, e) in zip(amplitudes, amplitudes[1:])
    )
    lo, hi = amplitudes[0]
    ratios = [((a / hi) ** 2, (b / lo) ** 2) for a, b in amplitudes[1:]]
    return [
        [math.floor(a * 10**9) / 10**9, math.ceil(b * 10**9) / 10**9] for a, b in ratios
    ]


def run():
    source = (HERE / "tours.json").read_bytes()
    data = json.loads(source)
    birth = data["births"]
    assert sorted((b["coin"], b["amplitudeHalves"]) for b in birth) == [
        (0, -1),
        (0, 1),
        (1, -1),
        (1, 1),
    ]
    idle = sum(F(b["amplitudeHalves"], 2) ** 2 for b in birth if b["left"] == 4)
    trials = {}
    for label, rows in data["checks"].items():
        R, T, first, second = delivered(data, label)
        a, b = [np.array(rows[0]["changes"][key][0]) for key in ("A", "B")]
        for r in rows:
            for name, v in zip(("A", "B"), (a, b), strict=True):
                assert r["changes"][name] == [v.tolist(), (-v).tolist()]
        phases = {echo(a, b, np.array(r["field"])) for r in first + second}
        assert len(phases) == 1
        phase = phases.pop()
        e = np.array(first[0]["field"])
        assert echo(-a, b, e) == -phase and echo(a, b, e, F(0)) == 0
        tags, p = detector(R, phase, idle)
        close(p, detector(T, phase, idle)[1])
        close(p[[0, 2, 1], 0], detector(R, -phase, idle)[1][:, 0])
        trials[label] = dict(
            dot=dot(a, b),
            phase=str(phase),
            ports_by_tag=p.tolist(),
            repeat_bright=(p[:, 0] ** 2).tolist(),
            forward_ramsey=ramsey(a, b, e, phase),
        )
        if label == "neutral":
            close(p[1, 0], p[2, 0])
            continue
        assert dot(a, b) == data["boundary_overlap"]
        light, middle, heavy = sorted(p[:, 0])
        intervals = bounds(phase)
        ratios = [middle / light, heavy / light]
        assert all(lo < x < hi for x, (lo, hi) in zip(ratios, intervals, strict=True))
        neutral = np.array(rows[0]["changes"]["B_neutral_reference"][0])
        for r in rows:
            assert r["changes"]["B_neutral_reference"] == [
                neutral.tolist(),
                (-neutral).tolist(),
            ]
        alt_phase = echo(a, neutral, e)
        trials[label].update(
            placement=launch_test(data, tags, first, second, p[:, 0]),
            source=fields(first, tags),
            receiver=fields(second, tags),
            bright_ratios=ratios,
            outward_bounds=intervals,
            equal_arm_source=detector(R, phase, F(1, 3))[1][:, 0].tolist(),
            opposite_idle_sign=detector(R, phase, idle, -1)[1][:, 0].tolist(),
            marked_paths=[1 / N] * N,
            # Same colour-compensated opening, route B uses neutral instead
            # of colour as contrast. This keeps the material charge unchanged.
            neutral_reference_phase=str(alt_phase),
            neutral_reference=detector(R, alt_phase, idle)[1][:, 0].tolist(),
            rounded_OW_match=all(
                k - F(1, 2) < lo < hi < k + F(1, 2)
                for k, (lo, hi) in zip((207, 3477), intervals, strict=True)
            ),
        )
    return dict(
        manifest_sha256=data["manifest_sha256"],
        tours_sha256=sha256(source).hexdigest(),
        h=str(STEP),
        kappa=ACTION,
        trials=trials,
    )


def rounded(x):
    if isinstance(x, (float, np.floating)):
        return round(float(x), 12)
    if isinstance(x, dict):
        return {k: rounded(v) for k, v in x.items()}
    if isinstance(x, list):
        return list(map(rounded, x))
    return x


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(rounded(run()), indent=2, allow_nan=False) + "\n"
    if args.verify:
        if json.loads(result) != json.loads((HERE / "readings.json").read_text()):
            raise SystemExit("Mismatch in the recorded port probabilities")
        print(
            "Echo, forward Ramsey signal, all output ports and work controls verified"
        )
    else:
        print(result, end="")
