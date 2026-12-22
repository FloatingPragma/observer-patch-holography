"""Acquire the ordinary calibration, fresh sector words, and uncensored native seam clocks."""

import argparse
import gzip
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

import numpy as np

from sector_words import PAIR, PATHS, TAUS, prepare
from surface import EDGES, FACES, MATCH, VECTORS, candidate, modular_rank, verify_orbits

HERE = Path(__file__).resolve().parent
DESIGN = "83c36ebc2733dab8a6860c55e4ce7de4116df721e513a45b8982b26ac7ba6663"
TRIALS = 2**49
FULL_WORDS = 2**48
MASTER = 261529
ACTIVE = (1, 3, 5)


def physics():
    stocks = [p / 3 for p in candidate.SECTORS]
    eye = np.eye(36)
    swap = eye.reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    minus = (eye - swap) / 2

    def cross(a, b):
        return candidate.probability(np.kron(a, b), minus)

    signs = {}
    for relation in (0, 1):
        a, b = stocks[0], stocks[1 - relation]
        probs = [cross(a, a), cross(b, b), cross(a, b)]
        law = np.prod(
            [
                [v if w & mask else 1 - v for w in range(8)]
                for v, mask in zip(probs, (4, 2, 1), strict=True)
            ],
            axis=0,
        )
        signs[relation] = law
    tag_error = 0.0
    for edge in EDGES:
        for s in (0.0, 0.5, sqrt(2)):
            for z, stock in enumerate(stocks):
                for j, op in enumerate(candidate.seam_kraus(tuple(edge), s)):
                    tag_error = max(
                        tag_error,
                        float(
                            abs(
                                op @ stock @ op.conj().T - (stock if j == z else 0)
                            ).max()
                        ),
                    )
    if tag_error > 3e-14:
        raise ValueError("The two logical readers cannot use a conserved tag")
    if not np.allclose([signs[z][list(ACTIVE)].sum() for z in (0, 1)], [4 / 9, 8 / 27]):
        raise ValueError("Unexpected ordinary clock law")
    return signs, tag_error


def cycle_counts(rng, n, law, active):
    on = np.asarray(active, dtype=int)
    off = np.array([i for i in range(8) if i not in active])
    p = law[on].sum()
    failures = int(rng.negative_binomial(n, p)) if n else 0
    signs = np.zeros(8, dtype=np.int64)
    signs[on] = rng.multinomial(n, law[on] / p)
    signs[off] = rng.multinomial(failures, law[off] / (1 - p))
    total = n + failures
    return [int(n), int(rng.binomial(total, 0.5)), signs.tolist()]


def panel(rng, name, t, rho, law, changed=False):
    p = prepare(rho, name, t)
    mom = p @ PAIR
    if not np.isclose(p.sum(), 1, atol=4e-15, rtol=0) or np.min(p) <= 0:
        raise ValueError("Nonfaithful preparation")
    counts = rng.multinomial(FULL_WORDS, p)
    lengths = []
    active = (0, 2, 4) if changed else ACTIVE
    for m in mom:
        same = int(rng.binomial(TRIALS, (1 + m) / 2))
        lengths.append(
            [
                cycle_counts(rng, TRIALS - same, law[0], active),
                cycle_counts(rng, same, law[1], active),
            ]
        )
    return {
        "path": name,
        "strain": t,
        "changed": changed,
        "words": counts.tolist(),
        "clock_edges": lengths,
    }


def individual(rng, law):
    n = 8192
    stocks = rng.integers(0, 2, (n, 12))
    launches = np.zeros(8, dtype=int)
    # The commissioning bank supplies the native correlated pair rather than a
    # presumed sector bias. Individual stocks survive every following booking.
    for i, j in EDGES[MATCH]:
        logs = rng.choice(8, size=n, p=law[1])
        launches += np.bincount(logs, minlength=8)
        selected = np.isin(logs, ACTIVE)
        stocks[selected, j] = stocks[selected, i]
    before = stocks.copy()
    word_hist = np.zeros(8, dtype=int)
    opportunities = np.zeros(30, dtype=int)
    ticks = np.zeros(30, dtype=int)
    rereads = 0
    for e, (i, j) in enumerate(EDGES):
        relation = (stocks[:, i] == stocks[:, j]).astype(int)
        live = np.arange(n)
        while live.size:
            u = rng.random(len(live))
            z = relation[live]
            probs = np.where(z[:, None] == 1, law[1], law[0])
            logs = np.sum(u[:, None] > np.cumsum(probs, axis=1), axis=1)
            word_hist += np.bincount(logs, minlength=8)
            opportunities[e] += len(live)
            ticks[e] += int(rng.binomial(len(live), 0.5))
            live = live[~np.isin(logs, ACTIVE)]
        # Sample outputs from the measured native projector at both addressed ends.
        for v in (i, j):
            prob = [
                candidate.probability(s / 3, candidate.SECTORS[1])
                for s in candidate.SECTORS
            ]
            stocks[:, v] = (rng.random(n) < np.asarray(prob)[stocks[:, v]]).astype(int)
            rereads += n
    return {
        "starts": n,
        "pair_source_signs": launches.tolist(),
        "service_signs": word_hist.tolist(),
        "pre_and_post_agree": int(np.sum(np.all(before == stocks, axis=1))),
        "branch_readings": rereads,
        "opportunities": opportunities.tolist(),
        "ticks": ticks.tolist(),
    }


def collect():
    if sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() != DESIGN:
        raise ValueError("Different prior design")
    law, err = physics()
    confirm = np.random.default_rng(MASTER)
    stocks = [
        ("ordinary", 8 / 27, 1),
        ("opposite_source", 4 / 9, 0),
        ("anticopy", -8 / 27, 1),
        ("independent", 0.0, None),
    ]
    record = {
        "source_design": DESIGN,
        "edgelist": EDGES.tolist(),
        "matching": MATCH.tolist(),
        "faces": FACES.tolist(),
        "native_vectors": VECTORS.tolist(),
        "symmetries": verify_orbits(),
        "squared_length_rank": modular_rank(8, 27),
        "trials_per_edge": TRIALS,
        "trials_per_word_bank": FULL_WORDS,
        "seed": MASTER,
        "sector_channel_max_error": err,
        "individual": individual(confirm, law),
        "calibration": {},
        "panels": {},
    }
    record["ordinary_clocks"] = [
        cycle_counts(confirm, TRIALS, law[z], ACTIVE) for z in (0, 1)
    ]
    for i, (label, rho, z) in enumerate(stocks):
        record["calibration"][label] = (
            None if z is None else confirm.multinomial(TRIALS, law[z]).tolist()
        )
        rng = np.random.default_rng(MASTER + 101 + 23 * i)
        menu = {
            "ordinary": (*PATHS, "ceiling_split"),
            "opposite_source": ("ceiling_split",),
            "anticopy": ("ceiling_split",),
            "independent": (),
        }[label]
        rows = [panel(rng, "ordinary", 0, rho, law)]
        for path in menu:
            for t in TAUS:
                for sign in (-1, 1):
                    rows.append(panel(rng, path, sign * t, rho, law))
        if i == 0:
            for t in (0.0, TAUS[0], -TAUS[0]):
                rows.append(panel(rng, "ceiling_split", t, rho, law, True))
        record["panels"][label] = rows
    return record


def verify(write):
    j = collect()
    raw = (json.dumps(j, sort_keys=True, separators=(",", ":")) + "\n").encode()
    path = HERE / "records.json.gz"
    if not path.exists() and write:
        with (
            path.open("wb") as file,
            gzip.GzipFile(filename="", fileobj=file, mode="wb", mtime=0) as f,
        ):
            f.write(raw)
    if gzip.decompress(path.read_bytes()) != raw:
        raise ValueError("Native acquisition differs from saved observations")
    print(
        f"Verified {sum(len(x) for x in j['panels'].values())} independent sector/clock panels and {j['individual']['starts']} individual complete sweeps."
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    verify(ap.parse_args().write)
