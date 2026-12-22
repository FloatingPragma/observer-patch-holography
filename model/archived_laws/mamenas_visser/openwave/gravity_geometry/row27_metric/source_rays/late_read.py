"""Calibrate and test local records continuing after the first native arrival."""

from collections import Counter
from fractions import Fraction
import hashlib
import json
import math
from zipfile import ZipFile


def threshold(positive, negative):
    keys = sorted(positive.keys() | negative.keys())
    correct = sum(positive.values())
    best = correct
    cut = keys[0]
    for i, key in enumerate(keys):
        correct += negative[key] - positive[key]
        candidate = keys[i + 1] if i + 1 < len(keys) else key + 1
        if correct > best:
            best = correct
            cut = candidate
    return best, cut


def histograms(raw, offset):
    return [Counter(raw[offset + j :: 32]) for j in range(16)]


def scores(raw, offset, weights):
    columns = [raw[offset + j :: 32] for j in range(16)]
    return Counter(map(lambda x: sum(a * b for a, b in zip(x, weights)), zip(*columns)))


def test(dir_, need, interval):
    result = {}
    total = 0
    declared = set()
    log = math.log(2 * 384 / 0.01)
    with ZipFile(dir_ / "late-records.zip") as z:
        metadata = json.loads(z.read("source.json"))
        need(
            metadata["design_sha256"]
            == hashlib.sha256((dir_ / "AFTER_ARRIVAL.md").read_bytes()).hexdigest(),
            "continuing-record preregistration",
        )
        for ch in range(2):
            for arm in range(3):
                for side in range(2):
                    n = 8192 if arm == 0 else 1024
                    banks = {}
                    for bank in range(2):
                        for cls in range(2):
                            key = f"{ch}-{arm}-{side}-{bank}-{cls}"
                            declared.add(key)
                            obs = z.read(key)
                            need(
                                len(obs) == 32 * n * (bank + 1),
                                "continuing cohort enrollment",
                            )
                            need(
                                max(obs[::2]) <= 120 and max(obs[1::2]) <= 4,
                                "four-sweep measurement domains",
                            )
                            banks[bank, cls] = obs
                            total += n * (bank + 1)
                    for remote, off in (("near", 0), ("far", 16)):
                        hh = [histograms(banks[0, k], off) for k in range(2)]
                        best = -1
                        single = None
                        weights = []
                        for j in range(16):
                            c0, c1 = hh[0][j], hh[1][j]
                            for sign in (1, -1):
                                c = [
                                    Counter({sign * v: w for v, w in x.items()})
                                    for x in (c0, c1)
                                ]
                                correct, cut = threshold(c[1], c[0])
                                if correct > best:
                                    best = correct
                                    single = (j, sign, cut)
                            sums = [sum(i * y for i, y in c.items()) for c in (c0, c1)]
                            squares = sum(
                                i * i * y for c in (c0, c1) for i, y in c.items()
                            )
                            pooled = Fraction(
                                n * squares - sum(x * x for x in sums), 2 * n * (n - 1)
                            )
                            weights.append(
                                round(
                                    Fraction((sums[1] - sums[0]) * 2**20, n)
                                    / (1 + pooled)
                                )
                            )
                        train = [scores(banks[0, k], off, weights) for k in range(2)]
                        correct, cut = threshold(train[1], train[0])
                        held = {}
                        for model in ("one_window", "linear"):
                            if model == "linear":
                                distributions = [
                                    scores(banks[1, k], off, weights) for k in range(2)
                                ]
                                cutoff = cut
                                design = {"integer_weights": weights, "threshold": cut}
                            else:
                                j, sign, cutoff = single
                                distributions = [
                                    Counter(
                                        sign * x for x in banks[1, k][off + j :: 32]
                                    )
                                    for k in range(2)
                                ]
                                design = {
                                    "feature": j,
                                    "sign": sign,
                                    "threshold": cutoff,
                                }
                            good = [
                                sum(w for v, w in dist.items() if (v >= cutoff) == cls)
                                for cls, dist in enumerate(distributions)
                            ]
                            bands = [interval(x, 2 * n, log) for x in good]
                            held[model] = {
                                "training": design,
                                "training_correct": correct
                                if model == "linear"
                                else best,
                                "held_class_n": 2 * n,
                                "held_correct_sham_launch": good,
                                "balanced_accuracy": sum(good) / (4 * n),
                                "interval": [
                                    sum(v[i] for v in bands) / 2 for i in range(2)
                                ],
                            }
                        if arm == 1:
                            need(
                                any(v["interval"][0] > 0.5 for v in held.values()),
                                "missing quiet launch positive control",
                            )
                        if arm == 2 and remote == "near":
                            need(
                                all(
                                    v["interval"][0] <= 0.5 <= v["interval"][1]
                                    for v in held.values()
                                ),
                                "material cuts transmit private data",
                            )
                        result[
                            f"{ch}-{('active', 'quiet', 'cut')[arm]}-{('left', 'right')[side]}-{remote}"
                        ] = held
        need(
            total == metadata["histories"]
            and set(z.namelist()) == declared | {"source.json"},
            "all continuing native words",
        )
    return {
        "histories": total,
        "held_receiver_decoders": len(result) * 2,
        "decoders": result,
    }
