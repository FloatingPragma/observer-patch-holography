"""Measure native spatial entropy stationarity from interior and exterior record banks."""

from itertools import combinations, product
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import USB, RER, archive_json, digest  # noqa: E402
from model.candidate_laws.mamenas_visser import candidate as law  # noqa: E402

SCHEDULE = ((0, 5), (0, 7), (1, 5), (1, 7))
EDGES = tuple(law.LABELLING)
TURN = {e: law.seam_kraus(e, math.sqrt(2))[0][:3, :3].real for e in EDGES}
IDENTITY = np.eye(3)
SQUARE = ((0, 0), (0, 1), (1, 0), (1, 1))
DIRECTION = np.array([-0.5, 0.5, 0.5, -0.5])
CELL_RISK = 0.01 / (2 * 16 * 4)
N_INTERIOR = 2**25
N_BOUNDARY = 2**22


def register(schedule, word):
    frames = [IDENTITY for _ in range(12)]
    factors = []
    for j, e in enumerate(schedule):
        a, b = e
        sign = (word >> j) & 1
        ov = (frames[a].T @ frames[b]) ** 2
        prob = (1 + (1 - 2 * sign) * ov.clip(0, 1)) / 2
        factors.append((e, prob))
        if sign:
            frames[a] = TURN[e] @ frames[a]
            frames[b] = TURN[e] @ frames[b]
    return factors, frames


def addresses(n):
    return np.indices((3,) * n, dtype=np.int8).reshape(n, -1).T


def weight(nodes, labels, factors):
    out = np.ones(len(labels))
    for (a, b), p in factors:
        out *= p[labels[:, nodes.index(a)], labels[:, nodes.index(b)]]
    return out


def random_screens(rng, schedule, labels, nodes, counts, prefix=0, skip=0):
    # Split real trials by the next live sign. State at a given prefix is
    # deterministic given the prepared labels. Counts are sufficient statistics.
    banks = {prefix: counts}
    for j in range(skip, len(schedule)):
        e = schedule[j]
        after = {}
        for w, stock in banks.items():
            _, frames = register(schedule[:j], w)
            dot = (frames[e[0]].T @ frames[e[1]])[
                labels[:, nodes.index(e[0])], labels[:, nodes.index(e[1])]
            ]
            minus = rng.binomial(stock, np.clip((1 - dot * dot) / 2, 0, 1))
            after[w] = stock - minus
            after[w + (1 << j)] = minus
        banks = after
    return banks


def proportion(yes, n):
    return np.array(
        [
            0 if not yes else beta.ppf(CELL_RISK / 2, yes, n - yes + 1),
            1 if yes == n else beta.ppf(1 - CELL_RISK / 2, yes + 1, n - yes),
        ]
    )


def score_interval(direction, probs):
    logs = np.log(probs)
    terms = direction[:, None] * logs
    return [float(terms.min(axis=1).sum()), float(terms.max(axis=1).sum())]


def small():
    rng = np.random.default_rng(120027)
    nodes = (0, 5, 7, 1)
    labels = addresses(4)
    counts = rng.multinomial(N_INTERIOR, np.ones(81) / 81)
    measured = random_screens(rng, SCHEDULE, labels, nodes, counts)
    exterior = {}
    for prefix in range(4):
        for b, c in product(range(3), repeat=2):
            source = np.column_stack(
                [np.zeros(3, int), np.full(3, b), np.full(3, c), np.arange(3)]
            )
            # Fresh exterior stock. Only the two boundary frame histories are needed.
            banks = random_screens(
                rng,
                SCHEDULE,
                source,
                nodes,
                rng.multinomial(N_BOUNDARY, [1 / 3] * 3),
                prefix,
                skip=2,
            )
            for w, v in banks.items():
                exterior[w, b, c] = int(v.sum())
    rows = []
    for w in range(16):
        fs, _ = register(SCHEDULE, w)
        lik = weight(nodes, labels, fs)
        p = lik.reshape(3, 3, 3, 3)
        r = p.sum(axis=-1) / p.sum()
        z = weight(nodes, labels, fs[2:]).reshape(3, 3, 3, 3).mean(axis=-1)
        np.testing.assert_allclose(
            z, np.broadcast_to(z[0], z.shape), rtol=0, atol=1e-14
        )
        pn = np.array([r[2, b, c] for b, c in SQUARE])
        zn = np.array([z[2, b, c] for b, c in SQUARE])
        s = float(-DIRECTION @ np.log(pn))
        area = float(DIRECTION @ np.log(zn))
        np.testing.assert_allclose(s, -area, atol=3e-15, rtol=0)
        joint = measured[w].reshape(3, 3, 3, 3).sum(axis=-1)
        num = joint.sum()
        base_counts = np.array([joint[2, b, c] for b, c in SQUARE])
        outside = np.array([exterior[w, b, c] for b, c in SQUARE])
        entropy_bound = score_interval(
            -DIRECTION, np.array([proportion(k, num) for k in base_counts])
        )
        outside_bound = score_interval(
            DIRECTION, np.array([proportion(k, N_BOUNDARY) for k in outside])
        )
        assert (
            entropy_bound[0] <= s <= entropy_bound[1]
            and outside_bound[0] <= area <= outside_bound[1]
        )
        # Display the number of distinct exterior labels with nonzero word likelihood.
        rows.append(
            dict(
                word=w,
                signs="".join("-" if w & (1 << j) else "+" for j in range(4)),
                probability=float(lik.mean()),
                observed_words=int(num),
                interior_counts=joint.tolist(),
                exterior_reads_per_pair=N_BOUNDARY,
                exterior_word_counts=[
                    [exterior[w, b, c] for c in range(3)] for b in range(3)
                ],
                entropy_slope=s,
                complement_slope=area,
                counted_entropy=float(-DIRECTION @ np.log(base_counts / num)),
                entropy_99=entropy_bound,
                counted_complement=float(DIRECTION @ np.log(outside / N_BOUNDARY)),
                complement_99=outside_bound,
                exterior_word_probabilities=z[0].tolist(),
                unweighted_exterior_support=(
                    weight(nodes, labels, fs[2:]).reshape(3, 3, 3, 3)[2] > 1e-14
                )
                .sum(axis=-1)
                .tolist(),
            )
        )
    np.testing.assert_allclose(
        rows[0]["entropy_slope"], math.log(6 / 5), atol=2e-15, rtol=0
    )
    assert sum(x["observed_words"] for x in rows) == N_INTERIOR
    return rows


def live_word(seed):
    rng = np.random.default_rng(seed)
    spec = rng.integers(3, size=12)
    polarization = IDENTITY[spec].copy()
    w = 0
    for j, e in enumerate(EDGES):
        a, b = e
        neg = rng.random() < (1 - float(polarization[a] @ polarization[b]) ** 2) / 2
        if neg:
            w |= 1 << j
            polarization[a] = TURN[e] @ polarization[a]
            polarization[b] = TURN[e] @ polarization[b]
    return w, spec.tolist()


def whole(seed):
    w, source = live_word(seed)
    factors, _ = register(EDGES, w)
    region = (0, 1, 5, 7, 10, 11)
    boundary = region[1:]
    outer = (2, 3, 4, 6, 8, 9)
    inside = [v for v in factors if set(v[0]).issubset(region)]
    outside = [v for v in factors if not set(v[0]).issubset(region)]
    assert all(0 not in e for e, _ in outside) and (5, 7) not in EDGES
    labs = addresses(12)
    fine = weight(region + outer, labs, factors)
    assert fine.sum() > 0
    p = fine.reshape(3**6, 3**6).sum(axis=1)
    p = (p / p.sum()).reshape((3,) * 6)
    zin = weight(region, addresses(6), inside).reshape((3,) * 6)
    zb = (
        weight(boundary + outer, addresses(11), outside)
        .reshape(3**5, 3**6)
        .mean(axis=1)
        .reshape((3,) * 5)
    )
    predicted = zin * zb[None, ...]
    np.testing.assert_allclose(p, predicted / predicted.sum(), atol=2e-16, rtol=5e-14)
    magnitudes = []
    examples = []
    skipped = 0
    for fixed in product(range(3), repeat=4):
        a, b, c, d = fixed
        for low in combinations(range(3), 2):
            for high in combinations(range(3), 2):
                points = [(a, b, low[i], high[j], c, d) for i, j in SQUARE]
                pr = np.array([p[k] for k in points])
                if pr.min() <= 1e-11:
                    skipped += 1
                    continue
                ext = np.array([zb[k[1:]] for k in points])
                si = -DIRECTION @ np.log(pr)
                so = DIRECTION @ np.log(ext)
                np.testing.assert_allclose(si, -so, atol=2e-13, rtol=0)
                magnitudes.append(abs(float(si)))
                if len(examples) < 2:
                    examples.append(
                        dict(interior_labels=points, bulk=float(si), exterior=float(so))
                    )
    assert len(magnitudes) + skipped == 729
    return dict(
        seed=seed,
        preparation=source,
        word=w,
        minus=w.bit_count(),
        word_probability=float(fine.mean()),
        interior=region,
        separator=boundary,
        exterior=outer,
        interior_seams=len(inside),
        remaining_seams=len(outside),
        evaluated_squares=len(magnitudes),
        omitted_below_resolution=skipped,
        positive_support_cutoff=1e-11,
        absolute_slope_min_median_max=np.quantile(magnitudes, [0, 0.5, 1]).tolist(),
        closure_max_cell_probability_error=float(
            abs(p - predicted / predicted.sum()).max()
        ),
        samples=examples,
    )


def run():
    cfg = archive_json("protocol.json")
    assert tuple(map(tuple, cfg["internal_seams"])) == EDGES
    return dict(
        local_law_sha256=digest(
            RER / "model/candidate_laws/mamenas_visser/candidate.py"
        ),
        usb_manifest_sha256=digest(USB / "manifest.json"),
        interior_screens=N_INTERIOR,
        four_port=small(),
        full_cell=[whole(i) for i in (470026, 470027)],
        no_condition_control=dict(
            each_interior_probability=1 / 3**6, exterior_response=0
        ),
    )


def verify_result(filename, data, digits):
    def portable(x):
        if isinstance(x, dict):
            return {k: portable(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [portable(v) for v in x]
        if isinstance(x, float):
            return float(f"{x:.{digits}g}")
        return x

    converted = portable(data)
    target = HERE / filename
    if "--write" in sys.argv:
        target.write_text(json.dumps(converted, indent=2, allow_nan=False) + "\n")
    else:
        assert converted == json.loads(target.read_text())


if __name__ == "__main__":
    verify_result("receipts.json", run(), 11)
    print(
        "Verified native spatial entropy balance on all 16 local words and two freely generated full-cell words."
    )
