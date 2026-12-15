"""A fixed F pilot tests candidate free trajectories, with no clock-rate input."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")
PAIR = OUT.with_name("paired_ranges.json")
STOPS = (7, 11, 19, 23)
RANKS = ((25, 40, 12, 11, 9, 10), (28, 30, 24, 13, 8, 9))
LATE = "f1dccbf32618f783b796390801743df487fed6225884e5d641b00069ec26c515"
SCALE = 10**12
# The coherent fraction of the original two-source preparations, in complex notation.
N = (0.5, 0)
X = (0.5, 0.5)
Y = (0.5, 0.5j)
Z = (0.8, 0)
CASES = (
    (N, N),
    (N, X),
    (N, Y),
    (N, Z),
    (X, N),
    (Y, N),
    (Z, N),
    ((0.4, 0.3 - 0.2j), (0.6, 0.1 - 0.45j)),
    ((1 / 3, 0.4j), (2 / 3, -0.4)),
)


def extract(root):
    """Read only the two-mark and alternating counts against F5, including the pilot."""
    meta = json.loads(PAIR.read_bytes())
    pins = meta["source_sha256"]

    def load(stem, expected):
        data = (root / (stem + ".json")).read_bytes()
        require(sha256(data).hexdigest() == expected, stem)
        return json.loads(data)

    path = load("collision_paths", pins["collision_paths"])
    first = load("collision_source", pins["collision_source"])
    later = load("collision_later", LATE)
    for trial in (path, first, later):
        require(trial["manifest_sha256"] == meta["manifest_sha256"], "registration")
    priority = [row[-1] for row in path["seams"]]
    require((tuple(priority[5::-1]), tuple(priority[-6:])) == RANKS, "edge order")
    require([path["line"][6::-1], path["line"][-7:]] == meta["arms"], "arms")
    require(
        first["masks"] == later["masks"] and first["grid"] == later["grid"] == SCALE,
        "grid",
    )
    masks = first["masks"]

    def reduce(words):
        return [
            sum(x for m, x in zip(masks, words, strict=True) if m.bit_count() == 2),
            sum(x for m, x in zip(masks, words, strict=True) if m in [5, 10]),
        ]

    rows = []
    for early, late in zip(
        (first["trials"][0], first["filtered"]), later["trials"], strict=True
    ):
        bank = []
        for case in range(9):
            u = early["joint"][first["settings"].index(f"{case}.7")][
                first["settings"].index("F5")
            ]
            v = [
                late["joint"][later["stops"].index(n)][len(later["pilots"]) + case][
                    later["pilots"].index("F5")
                ]
                for n in STOPS[1:]
            ]
            bank.append([reduce(k) for k in [u, *v]])
        rows.append(bank)
    return rows


def sector(path, ranks, labels):
    edges = [(path[i], path[i + 1]) for i in np.argsort(ranks)]
    block = Sector(edges, dict(zip(path, labels, strict=True)), [0] * len(edges))
    require(not np.any(block.fluxes), "same-charge marks")
    return block


def free(path, ranks, site, stops):
    """Spatial factor of one same-charge mark at the two output wires."""
    block = sector(path, ranks, [1 + int(i == site) for i in range(7)])
    taps = [
        next(
            j for j, w in enumerate(block.words) if w[block.owners.index(path[i])] == 2
        )
        for i in (3, 5)
    ]
    return np.array([block.evolve(n)[taps] for n in stops])


def pair(path, ranks, site, stops):
    x, y = [free(path, ranks, k, stops) for k in (site, site + 1)]
    return np.stack(
        [x[..., None] * [1, 0], y[..., None] * np.array([1, 1]) / np.sqrt(2)], axis=-1
    )


def tap(arms, recipe):
    w, h = recipe
    # Input is positive on the orthogonal *site* labels, before the booked mark turn.
    k = np.array([[w, h / np.sqrt(2)], [np.conj(h) / np.sqrt(2), 1 - w]])
    require(np.linalg.eigvalsh(k).min() > -1e-12, "launch")
    return np.einsum("nuai,ij,nubj->nab", arms, k, arms.conj()) / 2


def collision(path, ranks, age):
    """Read the alternating pattern after free propagation on four actual holders."""
    cols = []
    for x in (2, 3):
        for y in (2, 3):
            block = sector(path, ranks, [x, 1, 1, y])
            col = {}
            for word, amplitude in zip(block.words, block.evolve(age), strict=True):
                key = tuple(word[block.owners.index(k)] for k in path)
                if tuple(i for i, c in enumerate(key) if c != 1) in ((0, 2), (1, 3)):
                    col[key] = amplitude
            cols.append(col)
    matrix = np.array([[c.get(w, 0) for c in cols] for w in sorted(set().union(*cols))])
    effect = matrix.conj().T @ matrix
    require(abs(effect - (np.eye(4) - np.eye(4)[[0, 2, 1, 3]]) / 8) < 1e-11, "odd sign")
    return effect


def counts(effect, k, pilot):
    return np.array(
        [
            [np.trace(y).real, np.trace(effect @ y).real]
            for y in [np.kron(x, pilot) for x in k]
        ]
    )


def native():
    meta = json.loads(PAIR.read_bytes())
    left, right = meta["arms"]
    paths = ((left[:4], RANKS[0][:3], 3), (right[3:], RANKS[1][3:], 4))
    parts = [pair(left, RANKS[0], site, STOPS) for site in (4, 0)]
    mixed = [(tap(parts[0], x) + tap(parts[1], y)) / 2 for x, y in CASES]
    pilot = pair(right, RANKS[1], 4, (5,))[0, 1] @ np.ones(2) / np.sqrt(2)
    ref = np.outer(pilot, pilot.conj())
    require(abs(ref - np.diag([0.25, 0])) < 1e-11, "F after five")
    outputs = []
    for i, (p, r, n) in enumerate(paths):
        effect = collision(p, r, n)
        g = np.diag([0.5, 1]) if i else np.eye(2)
        outputs.append(
            np.stack([counts(effect, g @ k @ g, g @ ref @ g) for k in mixed])
        )
    special = pair(left, RANKS[0], 4, (7, 15, 19, 23))
    clean = tap(special, (0.5, 1j / np.sqrt(2)))
    pure = counts(collision(*paths[0]), clean, ref)
    det = np.linalg.det(clean).real
    return np.stack(outputs), pure, det


def contrast(t):
    b, c = np.moveaxis(np.asarray(t), -1, 0)
    if not (np.all(b > 0) and np.all((c >= 0) & (c <= b))):
        raise ValueError("nonempty two-mark records required")
    return 1 - 16 * c / b


def receipt(raw):
    data = json.loads(PAIR.read_bytes())
    full, pure, det = native()
    observed = np.asarray(raw) / SCALE
    require(abs(full - observed) < 4e-12, "independent propagation")
    s = contrast(observed)
    lo = s[..., ::2].max(axis=-1)
    hi = s[..., 1::2].min(axis=-1)
    require(hi - lo > 0.060, "ordered crossings")
    require(det > 3e-5, "interior comparison")
    # A distinct single-launch test. Use B-32 C > 0 without fitting any threshold.
    seed, trials = 2026121703, 2**25
    gen = np.random.default_rng(seed)
    b = gen.binomial(trials, pure[:, 0])
    c = gen.binomial(b, pure[:, 1] / pure[:, 0])
    samples = np.stack([b, c], axis=1)
    margin = np.abs(contrast(samples) - 0.5)
    require(np.sign(contrast(samples) - 0.5) == [-1, 1, -1, 1], "sampled order")
    risk = 2 * np.exp(-2 * b * (margin / 16) ** 2)
    require(risk.sum() < 1e-12, "finite precision")
    return dict(
        manifest_sha256=data["manifest_sha256"],
        group_sha256=data["source_sha256"]["collision_paths"],
        early_sha256=data["source_sha256"]["collision_source"],
        later_sha256=LATE,
        arms=data["arms"],
        priority=RANKS,
        stops=STOPS,
        grid=SCALE,
        keys=["two marks", "alternating"],
        arms_by_case=raw,
        thresholds=np.round((lo + hi) / 2, 8).tolist(),
        minimum_margins=np.round((hi - lo).min(axis=1) / 2, 8).tolist(),
        simple_launch=dict(
            writes=[7, 15, 19, 23],
            predicted_counts_per_trial=pure.round(11).tolist(),
            contrast=contrast(pure).round(9).tolist(),
            determinants=det.round(10).tolist(),
            trials_per_stop=trials,
            seed=seed,
            synthetic_counts=samples.tolist(),
            sample_contrast=contrast(samples).round(9).tolist(),
            risk_below=1e-12,
            fixed_threshold=0.5,
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", type=Path)
    args = parser.parse_args()
    rows = json.loads(OUT.read_bytes())["arms_by_case"]
    if args.verify and rows != extract(args.verify):
        raise ValueError("different flight records")
    print(json.dumps(receipt(rows), indent=2))
