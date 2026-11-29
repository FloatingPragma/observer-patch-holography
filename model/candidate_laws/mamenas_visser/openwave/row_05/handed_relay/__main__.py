"""Reproduce the native and exchanged payload readings at remote stations."""

import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

from ...observer_metrology.electron_spin import __main__ as charged
from . import instrument as meter

HERE = Path(__file__).resolve().parent
STARTS = 2**32
BUDGET = 32768
ALPHA = 0.01
SEEDS = (920401, 920419)
ARMS = ("real_relays", "positive_relay", "negative_relay", "exchange_control")
LOG = math.log(2 * BUDGET / ALPHA)


def draw(rng, probabilities, survival):
    full = np.append(survival * probabilities.ravel(), 1 - survival)
    # Native amplitudes are evaluated in floating point. Canonicalize at a
    # precision more than seven orders below the counting resolution.
    p = np.maximum(full.round(13), 0)
    counts = rng.multinomial(STARTS, p / p.sum())
    return counts.tolist()


def estimate(raw, depth, analyzer):
    n = sum(raw[:-1])
    if n + raw[-1] != STARTS or n < 1:
        raise ArithmeticError("Incomplete source enrollment")
    a = np.array(raw[:-1], dtype=np.int64).reshape(2**depth, 2, -1)
    core = float(a[:, 0, :].sum()) / n
    last = float(a[1::2].sum()) / n
    clicked = float(a[:, :, 0].sum()) / n
    radius = math.sqrt(LOG / (2 * n))
    if analyzer == "return":
        far = clicked, radius
    else:
        far = clicked - float(a[:, :, 2].sum()) / n, 2 * radius
    return {
        "source_return": (core, radius),
        "last_active": (last, radius),
        "remote": far,
    }


def minus(plus, negative):
    return plus[0] - negative[0], plus[1] + negative[1]


def remote_by_word(counts, depth, analyzer):
    groups = np.array(counts[:-1]).reshape(2**depth, 2, -1).sum(axis=1)
    results = {}
    for word, bins in enumerate(groups):
        n = int(bins.sum())
        if n:
            r = math.sqrt(LOG / (2 * n))
            results[word] = (
                (int(bins[0]) / n, r)
                if analyzer == "return"
                else (int(bins[0] - bins[2]) / n, 2 * r)
            )
    return results


def envelope(rows):
    def certified(item):
        return abs(item[1]) - item[2]

    example, value, error = max(rows, key=certified)
    return {
        "comparisons": len(rows),
        "resolved": sum(certified(r) > 0 for r in rows),
        "estimate_span": [min(v for _, v, _ in rows), max(v for _, v, _ in rows)],
        "interval_envelope": [
            min(v - e for _, v, e in rows),
            max(v + e for _, v, e in rows),
        ],
        "strongest_example": {"path": example, "estimate": value, "radius": error},
    }


def run():
    tag, survival, positive, clock = charged.source()
    if tag != 1 or not np.isclose(
        meter.overlap(positive, positive.conj()), 0, atol=1e-13
    ):
        raise ValueError("The selected material is not the enrolled conjugate pair")
    paths = meter.routes()
    rngs = [np.random.default_rng(s) for s in SEEDS]
    all_counts = [[], []]
    summaries = [defaultdict(list), defaultdict(list)]
    gauges = [defaultdict(dict), defaultdict(dict)]
    matched = [defaultdict(list), defaultdict(list)]
    one_sign_only = [0, 0]
    n_means = 0
    for path in paths:
        depth = len(path) - 1
        for probe in ("linear", "circular"):
            terminal = meter.body(path[-1], circular=probe == "circular")
            for arm in ARMS:
                tables = {name: {} for name in ("return", "helicity")}
                for name, v in (("positive", positive), ("negative", positive.conj())):
                    tree = meter.ensemble(path, arm, terminal, v, positive)
                    for analyzer in tables:
                        tables[analyzer][name] = meter.probabilities(
                            tree, v, terminal, positive, analyzer
                        )
                for analyzer, probs in tables.items():
                    for lab, rng in enumerate(rngs):
                        a = draw(rng, probs["positive"], survival)
                        b = draw(rng, probs["negative"], survival)
                        label = [list(path), probe, arm, analyzer]
                        all_counts[lab].append([*label, a, b])
                        plus, negative = (estimate(x, depth, analyzer) for x in (a, b))
                        n_means += 6
                        diff = {k: minus(p, negative[k]) for k, p in plus.items()}
                        for reading, (v, e) in diff.items():
                            key = f"{arm}/{probe}/distance_{depth}/{analyzer}/{reading}"
                            summaries[lab][key].append((list(path), v, e))
                        if arm in ("positive_relay", "negative_relay"):
                            if probe == "linear":
                                gauges[lab][(path, analyzer)][arm] = diff["remote"]
                            # Retrospective readback of every accessible common
                            # history from the same prespecified raw counts.
                            x, y = (remote_by_word(z, depth, analyzer) for z in (a, b))
                            one_sign_only[lab] += len(x.keys() ^ y.keys())
                            for word in sorted(x.keys() & y.keys()):
                                n_means += 2
                                v, e = minus(x[word], y[word])
                                matched[lab][analyzer].append(
                                    (
                                        [
                                            list(path),
                                            probe,
                                            arm,
                                            format(word, f"0{depth}b"),
                                        ],
                                        v,
                                        e,
                                    )
                                )
    if n_means > BUDGET:
        raise ValueError("The counting design exceeded its simultaneous family")
    for lab in range(2):
        for (path, analyzer), d in gauges[lab].items():
            a, da = d["positive_relay"]
            b, db = d["negative_relay"]
            key = f"balanced_relays/linear/distance_{len(path) - 1}/{analyzer}/remote"
            summaries[lab][key].append((list(path), (a + b) / 2, (da + db) / 2))
    raw = json.dumps(all_counts, separators=(",", ":")).encode() + b"\n"
    measured = {
        "schema": "oph.mv.ow05.handed_relay.v1",
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "charged_family_sha256": charged.CYCLIC_HASH,
        "charged_daughter_decoder_sha256": charged.ROLE_HASH,
        "tag": tag,
        "chart_level_mesh": [13, 64],
        "accepted_ticks": 64,
        "source_clock_opportunities": clock,
        "single_source_herald_probability": survival,
        "cell_paths": paths,
        "seeds": SEEDS,
        "starts_per_setting": STARTS,
        "simultaneous_confidence": 1 - ALPHA,
        "scalar_means": n_means,
        "mean_budget": BUDGET,
        "raw_uncompressed_sha256": sha256(raw).hexdigest(),
        "count_order": "Each station has rows [path, probe, law/relay, analyzer, positive-source counts, negative-source counts]. Order each enrollment by lexicographic booking word (0 hold, 1 active), source returns/misses, remote returns/misses or helicity +,0,-. The final bin counts source refusals.",
        "station_summaries": [
            {k: envelope(rows) for k, rows in s.items()} for s in summaries
        ],
        "same_booking_histories": [
            {
                "one_source_sign_only": only,
                "common_word_at_both_signs": {
                    k: envelope(rows) for k, rows in s.items()
                },
            }
            for only, s in zip(one_sign_only, matched, strict=True)
        ],
    }
    return measured, raw


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    measured, raw = run()
    summary = json.dumps(measured, indent=1, allow_nan=False) + "\n"
    summary_file, counts_file = HERE / "results.json", HERE / "counts.json.gz"
    if args.write:
        summary_file.write_text(summary, encoding="utf-8")
        counts_file.write_bytes(gzip.compress(raw, mtime=0))
    elif (
        summary_file.read_text() != summary
        or gzip.decompress(counts_file.read_bytes()) != raw
    ):
        raise SystemExit(
            "The two-station remote polarization readings differ from replay"
        )
    print(f"Reproduced both stations on {len(meter.routes())} cell paths.")


if __name__ == "__main__":
    main()
