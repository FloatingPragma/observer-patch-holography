"""Cross-price and conditional phase from disjoint Level 202 births."""

import argparse
import cmath
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import acos, acosh, copysign, exp
from pathlib import Path

from ....electric import repair_terms, swap_term

HERE = Path(__file__).resolve().parent
BIRTH = HERE.parents[1] / "row_04/confined_birth"
INPUTS = {
    "phases": BIRTH / "records.json",
    "series": BIRTH / "single/traces.json",
    "shots": BIRTH / "single/result.json",
    "pairs": HERE.parents[2] / "particles/observer_census/free_field/pairs.json",
    "scale": HERE.parent / "pulse_scale/comparison.json",
}
EPS = 3e-9
QSET = ("1/4", "17/40", "4251/10000", "1/2")


def series_record(labels, target, words, bank):
    # Compare sharp exchanges at the receiving seam. Each branch includes
    # the full motion of the collar coin. The equal coin weights cancel.
    J = target["write"]
    terms = repair_terms(6, 0) if J > 0 else repair_terms(0, 6)
    bills = {}
    for word, seq in zip(words, bank, strict=True):
        a = word[labels.index("receiver")]
        shifts = []
        for t in terms:
            if t.flux == a * J:
                swap = swap_term(t.left, t.right, t.flux)
                shifts.append(swap.flux - t.flux)
        assert shifts == [(1 - 2 * a) * J] * 2
        k = int(shifts[0])
        # Difference of expectations of the two electric squares is linear
        # in the incident mean, even with unread vacuum fluctuations.
        bills[word] = [(1 - 2 * a) * ((E + k) ** 2 - E**2) / 18 for E in map(Q, seq)]
    return bills


def signs(labels, writer, spectator, a):
    return tuple(
        a if i == "receiver" else 0 if i == writer else spectator for i in labels
    )


def prices(bills, labels, writer, spectator):
    readings = []
    for a in (0, 1):
        x = signs(labels, writer, spectator, a)
        y = tuple(1 if i == writer else z for i, z in zip(labels, x, strict=True))
        readings.append([b - a0 for a0, b in zip(bills[x], bills[y], strict=True)])
    assert readings[0] == readings[1] and readings[0][0] == 0
    return readings[0]


def calibrated(W):
    x, y, z, t = W[:4]
    c = ((y - x) + (t - z)) / (2 * (z - y))
    A = -9 * y / (2 * (1 - c))
    assert A
    return c, A


def price_prediction(c, A, num):
    a, b = Q(0), Q(1)
    out = []
    for n in range(num):
        d = 2 * c * b - a
        out.append(-A * (1 - (b - a)) / 9)
        a, b = b, d
    return out


def schedule(W, c, A):
    out = []
    for wait in QSET:
        q = Q(wait)
        signal = -9 * (1 - q) * sum(x * q**i for i, x in enumerate(W)) / A
        model = 2 * (1 - c) * q / (1 - 2 * c * q + q * q)
        # |r_n| <= 6/sqrt(29) < 1.12
        tail = Q(53, 25) * q ** len(W)
        assert abs(model - signal) < tail
        out.append(
            dict(
                q=wait,
                finite=float(signal),
                tail=float(tail),
                predicted=float(model),
                one_late=float(model / q),
            )
        )
    assert out[1]["finite"] + out[1]["tail"] < 0.5 < out[2]["finite"] - out[2]["tail"]
    return out


def angles(target, labels, writer, spectator):
    which = [k for k in labels if k != "receiver"]
    neighbours = list(product((0, 1), repeat=len(which)))
    x = signs(which, writer, spectator, 0)
    y = tuple(1 if i == writer else z for i, z in zip(which, x, strict=True))
    ratios = {}
    for n, row in target["contrasts"].items():
        v, w = [complex(*row[neighbours.index(i)]) / target["unit"] for i in (x, y)]
        assert min(abs(v), abs(w)) > 0.235
        ratios[int(n)] = w / v
    return {n: cmath.phase(v / ratios[0]) for n, v in ratios.items()}


def wave(n, c):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, 2 * c * b - a
    return a


def gains(phi, c, A):
    t = (phi[2] - 2 * phi[1]) / (2 * (1 - c) * A)
    return t + phi[1] / A, t


def distance(x, y):
    return abs(cmath.phase(cmath.exp(1j * (x - y))))


def spectral(phi, A):
    # m9 at c*=11/18 and the slope of the tangent with respect to m3.
    c = Q(11, 18)
    alpha = (
        896 * c**6 + 768 * c**5 - 480 * c**4 - 384 * c**3 + 72 * c**2 + 48 * c + 4
    ) / 2
    beta = alpha * 2 * (1 + c) - (9 - wave(9, c)) / (2 * (1 - c))
    sig = copysign(1, A)

    def p(n):
        return phi[n] * sig

    assert p(2) > EPS
    defect = p(9) - alpha * p(3) + beta * p(2)
    bound = (abs(defect) + (1 + alpha + beta) * EPS) / (p(2) - EPS)
    return float(defect), float(bound)


def pooled_check(target, labels, writer, phases):
    i = [k for k in labels if k != "receiver"].index(writer)
    words = list(product((0, 1), repeat=2))
    ratios = {}
    floors = []
    for n, row in target["contrasts"].items():
        joined = [
            sum(
                complex(*entry)
                for word, entry in zip(words, row, strict=True)
                if word[i] == bit
            )
            / target["unit"]
            for bit in (0, 1)
        ]
        ratios[int(n)] = joined[1] / joined[0]
        floors.extend(abs(v) for v in joined)
    err = max(
        distance(cmath.phase(z / ratios[0]), phases[n]) for n, z in ratios.items()
    )
    return min(floors), err


def profile(n, c):
    return (n - wave(n, c)) / (2 * (1 - c))


def planted():
    # A second pole. Adjust the first to keep both short angles equal.
    c0 = Q(11, 18)
    c2 = Q(9, 10)
    f = Q(1, 100)
    c1 = (c0 - f * c2) / (1 - f)

    def mix(n):
        return (1 - f) * profile(n, c1) + f * profile(n, c2)

    assert all(mix(n) == profile(n, c0) for n in (1, 2, 3))
    floor = (mix(9) - profile(9, c0)) / 108
    assert floor > Q(1, 1000)
    return float(floor)


def audit(material, raw):
    birth = material["phases"]
    shot = material["shots"]
    hashes = {k: sha256(v).hexdigest() for k, v in raw.items()}
    assert hashes["pairs"] == birth["pairs_sha256"]
    assert (
        hashes["series"] == shot["traces_sha256"]
        and hashes["phases"] == shot["inputs_sha256"]
    )
    assert birth["manifest_sha256"] == shot["manifest_sha256"]
    assert birth["shared"] == 26 and birth["rim_controls"] == 14
    reg = {tuple(row[:2]): row[8] for row in material["pairs"]}
    prior = material["scale"]["banks"]["registered"]
    rows = []
    times = 0
    fitted = []
    delays = []
    predictions = []
    pooled = []
    pooled_arm = []
    controls = []
    bounds = []
    for r, t, bank in zip(
        birth["records"], shot["contacts"], material["series"], strict=True
    ):
        assert r["faces"] == t["faces"] and r["owners"] == t["owners"]
        edges = reg[tuple(r["faces"])]
        active = [e for e in edges if e[8]]
        assert len({x for e in active for x in (e[0], e[3])}) == 2 * len(active)
        labels = [
            "receiver" if [e[0], e[3]] == r["owners"] else (e[0], e[3]) for e in active
        ]
        assert labels.count("receiver") == 1
        neighbours = [k for k in labels if k != "receiver"]
        assert neighbours == [tuple(x["owners"]) for x in r["controls"]]
        if not neighbours:
            continue
        words = list(product((0, 1), repeat=len(labels)))
        assert words[t["shot0"]] == tuple(int(e[6] != 0) for e in active)
        bills = series_record(labels, r, words, bank)
        for writer in neighbours:
            measured = []
            for s in range(2 ** (len(neighbours) - 1)):
                W = prices(bills, labels, writer, s)
                c, A = calibrated(W)
                assert c == Q(11, 18)
                assert W == price_prediction(c, A, len(W))
                delays.append(schedule(W, c, A))
                phi = angles(r, labels, writer, s)
                measured.append((W, phi))
                L, T = gains(phi, c, A)
                assert abs(L - T) < EPS / abs(A)
                fitted.append((L, T))
                errors = []
                for n, p in phi.items():
                    if not n:
                        continue
                    driver = float(A * (n - wave(n, c)))
                    e = distance(p, prior["scale"] * driver)
                    errors.append(e)
                    assert e < EPS + prior["error"] * abs(driver)
                    if n > 2:
                        times += 1
                        osc = float(wave(n, c))
                        error = distance(p, float(A) * (n * L - osc * T))
                        t_bound = 3 * EPS / (2 * abs(A) * (1 - c))
                        l_bound = t_bound + EPS / abs(A)
                        assert error < EPS + abs(A) * (n * l_bound + abs(osc) * t_bound)
                        predictions.append(error)
                defect, bound = spectral(phi, A)
                bounds.append(bound)
                controls.append(abs(A) * prior["scale"] * 0.01)
                rows.append(
                    dict(
                        faces=t["faces"],
                        to=t["owners"],
                        writer=writer,
                        other=s if len(neighbours) == 2 else None,
                        stationary=str(-A / 9),
                        price1=str(W[1]),
                        L=L,
                        T=T,
                        angles={str(n): round(p, 11) for n, p in phi.items()},
                        worst=max(errors),
                        defect=defect,
                    )
                )
            if len(measured) == 2:
                (w, p), (v, q) = measured
                assert v == w
                pooled.append(max(distance(p[k], q[k]) for k in p))
                pooled_arm.append(pooled_check(r, labels, writer, p))
    assert len(rows) == 16 and len(pooled) == 2
    assert all(d == delays[0] for d in delays)
    assert max(predictions) < 1e-6 and max(pooled) < 1e-8
    s = acosh(25 / 18)
    return dict(
        release=birth["release"],
        manifest_sha256=birth["manifest_sha256"],
        hashes=hashes,
        contacts=len({tuple(r["faces"]) for r in rows}),
        writers=len({r["writer"] for r in rows}),
        contexts=len(rows),
        angular_frequency=acos(11 / 18),
        half_rate=s,
        half_q=exp(-s),
        schedule=delays[0],
        summary=dict(
            sigma=prior["scale"],
            sigma_error=prior["error"],
            local_ranges=[[min(x), max(x)] for x in zip(*fitted, strict=True)],
            phase_checks=sum(len(r["angles"]) - 1 for r in rows),
            worst_phase=max(r["worst"] for r in rows),
            phase_held_after_two=times,
            worst_local=max(predictions),
            spectator=max(pooled),
            pooled_min_weight=min(x for x, _ in pooled_arm),
            pooled_max_error=max(x for _, x in pooled_arm),
            extra_line_min_miss=planted(),
            one_percent_min_miss=min(controls),
            remote_fraction_upper=dict(
                any_cos=max(bounds) / 0.03, free_band=max(bounds) / 0.74
            ),
        ),
        comparisons=rows,
    )


def run(replay):
    raw = {k: path.read_bytes() for k, path in INPUTS.items()}
    data = {k: json.loads(v) for k, v in raw.items()}
    if replay:
        from ...row_04.confined_birth import measure
        from ...row_04.confined_birth.single import read

        assert measure.measure(True) == data["phases"]
        assert read.collect() == data["series"]
    return audit(data, raw)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    args = argparse.ArgumentParser()
    args.add_argument("--replay", action="store_true")
    print(json.dumps(run(args.parse_args().replay), indent=2))
