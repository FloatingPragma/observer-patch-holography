"""Compare two live native spin rulers, their intrinsic area, and recorded entropy."""

import argparse
from itertools import combinations, product
import json
import math

import numpy as np
from scipy.spatial.transform import Rotation

import geometry as geo
import native as n

EPS = 1 / 32
N = 2**46
TAIL = 0.01 / 8192
SEED = 202611297174


def interval(count, trials, span=1):
    err = span * math.sqrt(math.log(2 / TAIL) / (2 * trials))
    return np.array([count / trials - err, count / trials + err])


def null_witness(singles):
    source = n.basis()
    entropy, early = n.scores()
    reduced = np.vstack([singles[n.INTERNAL], early, entropy]) @ source
    cols = max(
        combinations(range(12), 7), key=lambda k: abs(np.linalg.det(reduced[:, k]))
    )
    constraints = reduced[:6, cols]
    cofactor = np.array(
        [(-1) ** i * np.linalg.det(np.delete(constraints, i, axis=1)) for i in range(7)]
    )
    tangent = source[:, cols] @ cofactor
    tangent *= np.sign(entropy @ tangent) / np.abs(tangent).sum()
    return tangent, cols, np.linalg.det(reduced[:, cols])


def sample_rates(edge, p, sector, rng):
    if sector is None:
        hits = int(rng.binomial(N, p))
        return hits / N, interval(hits, N), [hits, N - hits]
    block = slice(3 * sector, 3 * sector + 3)
    r = n.law.seam_kraus(edge, math.sqrt(2))[sector][block, block].real
    rot = Rotation.from_matrix(r).as_rotvec()
    axis = rot / np.linalg.norm(rot)
    first = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
    first /= np.linalg.norm(first)
    detector = np.cross(axis, first)

    # A positive helicity stock transports as a signed vector. Per-trial outcomes are -1,0,+1.
    def spectrum(v):
        return np.array([(1 - v) ** 2 / 4, (1 - v * v) / 2, (1 + v) ** 2 / 4])

    score = detector @ r @ first
    active = int(rng.binomial(N, p))
    quiet = rng.multinomial(N - active, spectrum(0.0))
    live = rng.multinomial(active, spectrum(score))
    signed = int(live[2] + quiet[2] - live[0] - quiet[0])
    assert abs(score - math.sin(np.linalg.norm(rot))) < 1e-14
    return signed / N, interval(signed, N, 2), [quiet.tolist(), live.tolist()]


def slope_box(lo, ref, hi):
    lower = (hi[0] - lo[1]) / EPS
    upper = (hi[1] - lo[0]) / EPS
    vals = [x / y for x, y in product((lower, upper), ref)]
    return np.array([min(vals), max(vals)])


def weighted_box(weights, boxes):
    ends = weights[:, None] * np.array(boxes)
    return [ends.min(axis=1).sum(), ends.max(axis=1).sum()]


def entropy_bank(q, rng):
    lik = n.KERNEL.reshape(16, 27, 3).mean(axis=-1)
    norm = lik.sum(axis=1)
    logs = -np.log(lik / norm[:, None], where=lik > 0, out=np.zeros_like(lik))
    entropy = []
    data = []
    for t in (-EPS, EPS):
        p = lik * (1 / 27 + t * q)
        counts = rng.multinomial(N, p.ravel() / p.sum()).reshape(16, 27)
        score = (counts * logs).sum()
        entropy.append(interval(score, N, np.ptp(logs)))
        data.append(counts.tolist())
    lo, hi = entropy
    return dict(
        counts=data, slope_99=[(hi[0] - lo[1]) / (2 * EPS), (hi[1] - lo[0]) / (2 * EPS)]
    )


def modular_rank():
    prime = 101

    # phi -> 23 in F101; length rows use unnormalized differences on 2-unit edges.
    def point(v):
        return int(v) if abs(v) <= 1 else int(np.sign(v)) * 23

    raw = np.vectorize(point)(geo.VERT).astype("int64")
    jac = np.zeros((30, 12, 3), dtype="int64")
    for i, (a, b) in enumerate(n.EDGES):
        jac[i, a], jac[i, b] = raw[a] - raw[b], raw[b] - raw[a]
    trans = np.tile(np.eye(3, dtype=int), (1, 12))
    rot = np.array([np.cross(e, raw).ravel() for e in np.eye(3, dtype=int)])
    m = np.vstack([jac.reshape(30, 36), trans, rot]) % prime
    det = 1
    for i in range(36):
        j = next(j for j in range(i, 36) if m[j, i])
        if j != i:
            m[[i, j]] = m[[j, i]]
            det = -det
        pivot = int(m[i, i])
        det = det * pivot % prime
        for j in range(i + 1, 36):
            m[j] = (m[j] - m[j, i] * pow(pivot, -1, prime) * m[i]) % prime
    return det


def run():
    rng = np.random.default_rng(SEED)
    after = n.single()
    before = n.single(before=True)
    ref = after.mean(axis=1)
    ordinary = n.designated()
    blind, cols, minor = null_witness(after)
    entropy, early = n.scores()
    grads = np.array(
        [geo.derivative(v)[0]["fixed_volume_area_slope"] for v in np.eye(30)]
    )
    candidates = [
        (n.EDGES[i], n.EDGES[j])
        for i in n.INTERNAL
        for j in n.INTERNAL
        if i != j and set(n.EDGES[i]) & set(n.EDGES[j])
    ]
    pair = max(candidates, key=lambda e: abs(n.double(*e) @ blind))
    double = n.double(*pair)
    answer = {}
    for label, q in (("designated", ordinary), ("blind", blind)):
        dq = after @ q
        assert (
            np.max(abs(before @ q)) < 2e-14
            and np.max(abs(dq[[i for i in range(30) if i not in n.INTERNAL]])) < 1e-14
        )
        assert np.all(1 / 27 - EPS * abs(q) > 0)
        reports = {}
        for name, sector in (("direct", None), ("triplet_0", 0), ("triplet_1", 1)):
            bands = []
            raw = []
            for e, p, d in zip(n.EDGES, ref, dq, strict=True):
                result = [
                    sample_rates(e, p + t * d, sector, rng) for t in (-EPS, 0.0, EPS)
                ]
                box = slope_box(*[v[1] for v in result])
                assert box[0] < 2 * d / p < box[1]
                bands.append(box.tolist())
                raw.append([v[2] for v in result])
            reports[name] = dict(
                edge_length_slope_99=bands,
                area_slope_99=weighted_box(grads, bands),
                counts=raw,
            )
        region = []
        gluing = []
        for t in (-EPS, 0.0, EPS):
            gain = 1 + t * dq / ref
            positions = geo.embedded(2 * gain)
            volume, area = geo.regional(positions)
            full = geo.regional(positions, region=set(range(12)))
            v0, a0 = geo.regional(geo.VERT)
            region.append(
                dict(
                    t=t,
                    volume=volume,
                    area=area,
                    area_at_fixed_volume=area * (v0 / volume) ** (2 / 3),
                    full=full.tolist(),
                )
            )
            gluing.append([geo.face_consistency(gain, s) for s in (0, 1)])
        eb = entropy_bank(q, rng)
        assert eb["slope_99"][0] < entropy @ q < eb["slope_99"][1]
        counts = []
        for t in (-EPS, EPS):
            prob = double @ (1 / 27 + t * q)
            counts.append(int(rng.binomial(N, prob)))
        lo, hi = [interval(k, N) for k in counts]
        db = [(hi[0] - lo[1]) / (2 * EPS), (hi[1] - lo[0]) / (2 * EPS)]
        assert db[0] < double @ q < db[1]
        calc = geo.derivative(2 * dq / ref)
        for row in reports.values():
            assert (
                row["area_slope_99"][0]
                < calc[0]["fixed_volume_area_slope"]
                < row["area_slope_99"][1]
            )
        answer[label] = dict(
            source=q.tolist(),
            entropy_slope=entropy @ q,
            pre_exterior_entropy_slope=early @ q,
            entropy_bank=eb,
            post_activation_slopes=dq.tolist(),
            geometry=calc,
            finite_arm_shapes=region,
            face_checks=gluing,
            sensors=reports,
            consecutive_occurrence=dict(
                pair=pair, counts=counts, slope=double @ q, held_99=db
            ),
        )
    return n.source.portable(
        dict(
            seed=SEED,
            per_bank=N,
            edges=n.EDGES,
            reference_p=ref.tolist(),
            null_columns=cols,
            null_minor=minor,
            anchored_rigidity_det_mod_101=modular_rank(),
            area_gradient_wrt_lengths=grads.tolist(),
            results=answer,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    file = n.HERE / "observations.json"
    if parser.parse_args().write:
        file.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    else:
        assert json.loads(file.read_text()) == result
    print(
        "Verified both material rulers, the fixed-volume body, the entropy sources and consecutive native contacts."
    )
