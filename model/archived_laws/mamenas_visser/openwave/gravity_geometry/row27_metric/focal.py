"""Two addressed exterior detectors on the registered entropy source and local launch."""

import argparse
from itertools import product
import json
import math

import numpy as np
from mpmath import iv

from run import EPS, HERE, TURNS, exterior, law, paths, portable
from ruler import ALLOCATION, bounds

SITES = (8, 9)
N = 2**44
CSS = 2**43
SMALL = 2**15
FRAMES = np.stack(
    [
        (
            (TURNS[0][3] if w // 2 else np.eye(3))
            @ (TURNS[0][2] if w % 2 else np.eye(3))
        ).T
        for w in range(4)
    ]
)


def rate(k, n):
    # Every count is a held Bernoulli marginal, including each joint-bank detector.
    e = math.sqrt(math.log(2 / ALLOCATION) / (2 * n))
    return iv.mpf([max(0, k / n - e), min(1, k / n + e)])


def make_detectors(sector, rng):
    vectors = law.port_vectors()[sector]
    chord = vectors[list(SITES)] - vectors[1]
    chord /= np.linalg.norm(chord, axis=1)[:, None]
    controls = {}
    det = {}
    for i, a in enumerate(SITES):
        ops = law.seam_kraus((1, a), math.sqrt(2))
        for d, pointer in enumerate(chord):
            f = np.zeros(6)
            f[3 * sector : 3 * sector + 3] = pointer
            target = np.outer(f, f)
            p = 1 - law.probability(law.channel(ops, target), target)
            obtained = int(rng.binomial(CSS, p))
            band = rate(obtained, CSS)
            assert band.a < p < band.b
            det[i, d] = (p, band)
            controls[f"{a}/{d}"] = dict(
                active_trials=CSS, changed=obtained, model=p, held=bounds(band)
            )
    turns = [law.seam_kraus((1, a), math.sqrt(2))[0][:3, :3].real for a in SITES]
    return chord, turns, det, controls


def activate(v, axis, sector):
    if sector:
        return np.ones(v.shape[:-1]) / 2
    return (1 - (v @ axis) ** 2) / 2


def experiment(material, chord, turns, det, sector, swap, order, retain_marks=False):
    # Each branch retains the sender stock and both local receiver statuses.
    slots = [(i, i ^ swap) for i in order]
    output = np.zeros((4, 4))
    for first, second in product((0, 1), repeat=2):
        if len(slots) == 1 and second:
            continue
        frame = FRAMES
        p = material.copy()
        clicks = np.zeros(2)
        for (site, axis), on in zip(slots, (first, second)):
            prob = activate(frame, chord[axis], sector)
            p *= prob if on else 1 - prob
            if on:
                frame = frame @ turns[site].T
                clicks[site] = det[site, axis][0]
        q = p.sum()
        left, right = clicks
        word = sum(on << site for (site, _), on in zip(slots, (first, second)))
        output[word] += q * np.array(
            [
                (1 - left) * (1 - right),
                left * (1 - right),
                (1 - left) * right,
                left * right,
            ]
        )
    np.testing.assert_allclose(output.sum(), 1.0, rtol=0, atol=3e-15)
    return output if retain_marks else output.sum(axis=0)


def direct(material, chord, turns, det, sector, swap, order, rng):
    # A fresh, explicit single-pulse propagation through the two actual terminal probes.
    picks = rng.choice(12, size=SMALL, p=material.ravel())
    center = FRAMES.reshape(12, 3)[picks].copy()
    observed = np.zeros(SMALL, dtype=int)
    for site in order:
        axis = site ^ swap
        marks = rng.random(SMALL) < activate(center, chord[axis], sector)
        center[marks] = center[marks] @ turns[site].T
        phys = marks & (rng.random(SMALL) < det[site, axis][0])
        observed |= phys.astype(int) << site
    return np.bincount(observed, minlength=4)


def complete(sector, turns, angle):
    rng = np.random.default_rng(270819030 + sector)
    unit = 2**46
    gains = {}
    for i, a in enumerate(SITES):
        ops = law.seam_kraus((1, a), math.sqrt(2))
        for d in range(3):
            target = np.diag(np.eye(6)[3 * sector + d])
            model = 1 - law.probability(law.channel(ops, target), target)
            count = int(rng.binomial(CSS, model))
            gains[i, d] = model, rate(count, CSS), count
    receipts = {}
    bearings = {}
    expected = 0.5 if sector else 1 / 3
    for launch in (0, 1):
        kernel = paths(bool(launch))
        for t in (-EPS, 0.0, EPS):
            material = exterior(t, kernel)
            for order in ((0, 1), (1, 0)):
                strata = rng.multinomial(unit, np.full(9, 1 / 9))
                mark_counts = np.zeros(4, dtype=np.int64)
                pooled = np.zeros(4)
                terminal = [iv.mpf(0), iv.mpf(0)]
                raw = []
                for a, b in product(range(3), repeat=2):
                    n = int(strata[3 * a + b])
                    detector = {(0, 0): gains[0, a], (1, 1): gains[1, b]}
                    p = experiment(
                        material,
                        np.eye(3)[[a, b]],
                        turns,
                        detector,
                        sector,
                        0,
                        order,
                        True,
                    )
                    draw = rng.multinomial(n, p.ravel() / p.sum()).reshape(4, 4)
                    raw.append(draw.tolist())
                    counts = draw.sum(axis=0)
                    mark_counts += draw.sum(axis=1)
                    pooled += p.sum(axis=1) / 9
                    for i, d, ids in ((0, a, [1, 3]), (1, b, [2, 3])):
                        terminal[i] += rate(int(counts[ids].sum()), n) / (
                            9 * gains[i, d][1]
                        )
                target = np.array(
                    [
                        (1 - expected) ** 2,
                        expected * (1 - expected),
                        expected * (1 - expected),
                        expected**2,
                    ]
                )
                np.testing.assert_allclose(pooled, target, rtol=0, atol=2e-15)
                assert all(
                    rate(int(k), unit).a < q < rate(int(k), unit).b
                    for k, q in zip(mark_counts, target)
                )
                assert all(v.a < expected < v.b for v in terminal)
                mask = iv.atan2(
                    (terminal[1] - terminal[0]) * iv.sin(angle / 2),
                    (terminal[0] + terminal[1]) * iv.cos(angle / 2),
                )
                bearings[t, launch, order] = mask
                name = f"{t}/{launch}/{order[0]}"
                receipts[name] = dict(
                    strata=strata.tolist(),
                    joint_mark_material_counts=raw,
                    mark_counts=mark_counts.tolist(),
                    terminal_99=[bounds(x) for x in terminal],
                )
    response = {}
    for order in ((0, 1), (1, 0)):
        diff = (bearings[EPS, 1, order] - bearings[EPS, 0, order]) - (
            bearings[-EPS, 1, order] - bearings[-EPS, 0, order]
        )
        response[str(order[0])] = bounds(diff)
        assert diff.a < 0 < diff.b
    return dict(
        per_arm=unit,
        seed=270819030 + sector,
        predicted_single=expected,
        gain_counts={f"{i}/{d}": v[2] for (i, d), v in gains.items()},
        receipts=receipts,
        source_bearing_response_99=response,
    )


def execute():
    iv.dps = 40
    rng = np.random.default_rng(270819012)
    rulers = json.loads((HERE / "ruler.json").read_text())
    result = []
    for sector in (0, 1):
        chord, turns, det, controls = make_detectors(sector, rng)
        receipts = {}
        exact = {}
        banks = {}
        angle = iv.mpf(rulers["sectors"][sector]["receiver_face"]["angle_radians"])
        # Changes to the bearing use the very same angular calibration in every arm.
        # Propagate that shared gain after performing the rational arm subtractions.
        for launch in (0, 1):
            kernel = paths(bool(launch))
            for t in (-EPS, 0.0, EPS):
                material = exterior(t, kernel)
                for cross in (0, 1):
                    for mode, slots in (
                        ("L", (0,)),
                        ("R", (1,)),
                        ("LR", (0, 1)),
                        ("RL", (1, 0)),
                    ):
                        k = (t, launch, cross, mode)
                        tag = f"{t}/{launch}/{cross}/{mode}"
                        q = experiment(
                            material, chord, turns, det, sector, cross, slots
                        )
                        counts = rng.multinomial(N, q / q.sum())
                        raw = direct(
                            material, chord, turns, det, sector, cross, slots, rng
                        )
                        assert np.max(np.abs(raw / SMALL - q)) < 0.015
                        b = []
                        m = []
                        for i, ids in enumerate(([1, 3], [2, 3])):
                            gain, ticket = det[i, i ^ cross]
                            b.append(rate(int(counts[ids].sum()), N) / ticket)
                            m.append(q[ids].sum() / gain)
                        receipts[tag] = dict(
                            model=q.tolist(),
                            counts=counts.tolist(),
                            event_level=raw.tolist(),
                        )
                        exact[k] = m
                        banks[k] = b

        def values(t, launch, cross, mode, db):
            if mode == "isolated":
                return db[t, launch, cross, "L"][0], db[t, launch, cross, "R"][1]
            if mode == "order_average":
                return tuple(
                    (db[t, launch, cross, "LR"][i] + db[t, launch, cross, "RL"][i]) / 2
                    for i in (0, 1)
                )
            return db[t, launch, cross, mode]

        pulse = {}
        for cross, mode in product((0, 1), ("isolated", "LR", "RL", "order_average")):
            rows = []
            model_angle = []
            slopes = []
            for t in (-EPS, 0.0, EPS):
                a = values(t, 0, cross, mode, exact)
                b = values(t, 1, cross, mode, exact)
                al = values(t, 0, cross, mode, banks)
                bl = values(t, 1, cross, mode, banks)
                left = b[0] - a[0]
                right = b[1] - a[1]
                intervals = [bl[0] - al[0], bl[1] - al[1]]
                # Axis-aligned normalized angular difference is small. The subtraction
                # identity for atan is stable under a shared uncertain opening angle.
                xa = (a[1] - a[0]) / (a[0] + a[1])
                xb = (b[1] - b[0]) / (b[0] + b[1])
                xai = (al[1] - al[0]) / (al[0] + al[1])
                xbi = (bl[1] - bl[0]) / (bl[0] + bl[1])
                factor = iv.tan(angle / 2)
                ang = iv.atan2(factor * (xbi - xai), 1 + factor**2 * xai * xbi)
                fa = math.tan(math.pi / 6)
                mangle = math.atan(fa * xb) - math.atan(fa * xa)
                assert ang.a <= mangle <= ang.b
                rows.append(
                    dict(
                        t=t,
                        launch_excess=[left, right],
                        excess_99=[bounds(z) for z in intervals],
                        bearing_shift=mangle,
                        bearing_99=bounds(ang),
                    )
                )
                slopes.append(ang)
                model_angle.append(mangle)
            response = slopes[2] - slopes[0]
            pulse[f"{cross}/{mode}"] = dict(
                arms=rows,
                source_bearing_response=model_angle[2] - model_angle[0],
                source_bearing_99=bounds(response),
            )
        compare = {}
        for d in (0, 1):
            gaps = []
            intervals = []
            for t, launch in product((-EPS, 0.0, EPS), (0, 1)):
                left = exact[t, launch, d, "L"][0]
                right = exact[t, launch, 1 ^ d, "R"][1]
                gaps.append(float(right - left))
                sep = banks[t, launch, 1 ^ d, "R"][1] - banks[t, launch, d, "L"][0]
                assert sep.a < 0 < sep.b
                intervals.append(bounds(sep))
            compare[str(d)] = dict(
                max_exact_address_difference=max(abs(x) for x in gaps),
                all_source_launch_held_99=intervals,
            )
        if sector == 0:
            assert pulse["0/isolated"]["source_bearing_99"][0] > 0
            assert pulse["1/isolated"]["source_bearing_99"][1] < 0
            assert (
                abs(
                    pulse["0/isolated"]["source_bearing_response"]
                    + pulse["1/isolated"]["source_bearing_response"]
                )
                < 1e-14
            )
        else:
            assert (
                max(abs(x["source_bearing_response"]) for x in pulse.values()) < 1e-14
            )
        result.append(
            dict(
                active_calibrations=controls,
                arms=receipts,
                pulse=pulse,
                same_polarization_at_two_addresses=compare,
                uniformly_random_orthogonal_polarizers=complete(sector, turns, angle),
            )
        )
    return portable(
        dict(
            seed=270819012,
            per_arm=N,
            event_replay_per_arm=SMALL,
            apertures=SITES,
            mark_words=["neither", "8 only", "9 only", "both"],
            elementary_error=ALLOCATION,
            sectors=result,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--write", action="store_true")
    result = execute()
    archive = HERE / "focal.json"
    if parser.parse_args().write:
        archive.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    else:
        assert result == json.loads(archive.read_text())
    print(
        "Verified the two-address polarization exchanges, source and launch controls, and both encounter orders."
    )
