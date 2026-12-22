"""Acquire ordinary native veto records, confirmed tags, first-booking lengths and held words."""

import hashlib
import json
import zipfile

import numpy as np

from held import T, arms, prepare
from scan import EDGES, MATCH, PAIR, HERE
from surface import VECTORS, candidate, reconstruct, surface

RAW_N = 2**18
CLOCK_N = 2**48
WORDS_N = 2**46
ACTIVE = (1, 3, 5)
RNG_SEED = 60026113


def native(t):
    stocks = []
    for i, vec in enumerate(VECTORS):
        axis = int(np.argmin(abs(vec)))
        pure = np.diag(np.eye(3)[axis])
        block = (1 - float(t)) * np.eye(3) / 3 + float(t) * pure
        left = np.zeros((6, 6))
        left[:3, :3] = block
        right = np.zeros((6, 6))
        right[3:, 3:] = block
        stocks.append((left, right))
    counts = []
    errors = []
    for i, j in EDGES:
        dist = []
        for rel in (0, 1):
            a, b = stocks[i][0], stocks[j][rel]
            qs = [
                (1 - candidate.probability(x, y)) / 2
                for x, y in ((a, a), (b, b), (a, b))
            ]
            dist.append(
                np.array(
                    [
                        np.prod(
                            [
                                q if word & bit else 1 - q
                                for q, bit in zip(qs, (4, 2, 1))
                            ]
                        )
                        for word in range(8)
                    ]
                )
            )
        counts.append(dist)
        for amp in (0.0, 1.0, 2**0.5):
            ops = candidate.seam_kraus((i, j), amp)
            for rho, tag in [
                (stock[k], k) for stock in (stocks[i], stocks[j]) for k in (0, 1)
            ]:
                law = [
                    candidate.probability(candidate.channel(ops, rho), proj)
                    for proj in candidate.SECTORS
                ]
                errors.extend(abs(x - float(tag == k)) for k, x in enumerate(law))
    return np.array(counts), float(max(errors))


def timed(rng, n, prob):
    q = prob[list(ACTIVE)].sum()
    fail = n + rng.negative_binomial(n, q) if n else 0
    ticks = rng.binomial(fail, 0.5)
    good = np.array([i in ACTIVE for i in range(8)])
    words = np.zeros(8, dtype=np.int64)
    words[good] = rng.multinomial(n, prob[good] / q)
    words[~good] = rng.multinomial(fail - n, prob[~good] / (1 - q))
    return {
        "starts": int(n),
        "ticks": int(ticks),
        "visits": int(fail),
        "signs": words.tolist(),
    }


def direct(rng, iso):
    tags = rng.integers(0, 4096, size=RAW_N, dtype=np.uint16)
    record = np.empty((RAW_N, 8), dtype=np.uint8)
    record[:, 0] = tags % 256
    record[:, 1] = tags // 256
    for n, e in enumerate(np.flatnonzero(MATCH)):
        i, j = EDGES[e]
        rel = ((tags >> i) ^ (tags >> j)) & 1
        helper = rng.choice(8, size=RAW_N, p=iso[e, 0])
        x = rng.random(RAW_N)
        ab = np.empty(RAW_N, dtype=np.uint8)
        for bit in (0, 1):
            take = rel == bit
            ab[take] = np.searchsorted(np.cumsum(iso[e, bit]), x[take])
        record[:, 2 + n] = (8 * helper + ab).astype(np.uint8)
    return record.tobytes()


def main():
    for f, h in json.loads((HERE / "cell.json").read_bytes())["source_sha256"].items():
        if hashlib.sha256((HERE.parents[6] / f).read_bytes()).hexdigest() != h:
            raise ValueError("Native source changed")
    iso, e0 = native(0)
    pol, e1 = native(T)
    rngs = [np.random.default_rng(x) for x in np.random.SeedSequence(RNG_SEED).spawn(5)]
    raw = direct(rngs[0], iso)
    calibration = []
    for rel in (0, 1):
        p = np.outer(iso[0, 0], iso[0, rel]).ravel()
        calibration.append(rngs[1].multinomial(CLOCK_N, p).reshape(8, 8).tolist())
    costs = [
        timed(rngs[2], CLOCK_N, pol[np.flatnonzero(MATCH == kind)[0], rel])
        for kind in (True, False)
        for rel in (0, 1)
    ]
    data = {
        "direct_starts": RAW_N,
        "clock_starts": CLOCK_N,
        "word_starts": WORDS_N,
        "seed": RNG_SEED,
        "positive_clipped_sign_words": ACTIVE,
        "source_AB_helper_counts": calibration,
        "ordinary_calibration_times": costs,
        "operator_max_sector_error": max(e0, e1),
        "native_sign_probabilities": pol.tolist(),
        "arms": [],
    }
    for name, x in arms():
        word, pts = prepare(name, x)
        hist = rngs[3].multinomial(WORDS_N, word)
        probes = []
        means = word @ PAIR
        for j in range(len(EDGES)):
            same = int(rngs[4].binomial(CLOCK_N, (1 + means[j]) / 2))
            probes.append(
                [
                    timed(rngs[4], s, pol[j, rel])
                    for rel, s in enumerate((same, CLOCK_N - same))
                ]
            )
        ls = [sum(t["ticks"] for t in pair) / CLOCK_N for pair in probes]
        decoded = reconstruct(np.array(ls), pts)
        cuts = surface(decoded)
        data["arms"].append(
            {
                "name": name,
                "step": x,
                "prior_or_conditioned": "independent held word preparation"
                if x
                else "ordinary six-veto posterior",
                "histogram": hist.tolist(),
                "edges": probes,
                "high_precision_mesh_estimate": cuts.tolist(),
                "registered_densities": word.tolist(),
                "independent_prepared_coordinates": pts.tolist(),
            }
        )

    def output(f, name, content):
        info = zipfile.ZipInfo(name, (2026, 11, 29, 0, 0, 0))
        info.compress_type = zipfile.ZIP_DEFLATED
        f.writestr(info, content)

    with zipfile.ZipFile(HERE / "records.zip", "w") as f:
        output(f, "direct.bin", raw)
        output(
            f,
            "banks.json",
            json.dumps(data, separators=(",", ":"), sort_keys=True) + "\n",
        )
    print(
        "all fair starts",
        len(raw) // 8,
        "held shape arms",
        len(data["arms"]),
        "native sector leakage",
        data["operator_max_sector_error"],
    )


if __name__ == "__main__":
    main()
