"""Independent receiver-only, public-route and blinded classifier reconstruction."""

from fractions import Fraction
import json
from zipfile import ZipFile

import numpy as np
from scipy.stats import beta


def herald(path):
    experiment, hits = {}, [0, 0]
    enrollment = [0, 0]
    with ZipFile(path / "herald-records.zip") as z:
        protocol = json.loads(z.read("protocol.json"))
        for name, job in sorted(protocol["jobs"].items()):
            words = np.frombuffer(z.read(name), dtype="<u2").reshape(-1, 6)
            heralded = words[:, 0] == 40
            assert len(words) == 8192 and (words[~heralded, 2] == 65535).all()
            data = words[heralded]
            assert (
                data[:, 3]
                == np.where(data[:, 2] == 65535, 97, 1 + (data[:, 2] - 1) // 38)
            ).all()
            count = int((data[:, 3] <= 64).sum())
            n = len(data)
            experiment[name] = [count, n, int((data[:, 1] != 2).sum())]
            r = job["release"]
            enrollment[r] += n
            hits[r] += count
    # Compute the exact consequences of a fair wrong-line sign and an always-positive right line.
    conditional = []
    for tilt in [Fraction(-1, 24), Fraction(1, 24)]:
        priors = [
            Fraction(w, 9) + sgn * tilt for w, sgn in zip([4, 2, 2, 1], [1, -1, -1, 1])
        ]
        surviving = [p / 2 ** (20 * wrong) for p, wrong in zip(priors, [1, 2, 0, 1])]
        conditional.append([x / sum(surviving) for x in surviving])
    tv = sum(abs(a - b) for a, b in zip(*conditional)) / 2
    assert hits == [0, 7330] and enrollment == [7136, 7346]
    return dict(
        arm_hits_accepted_nonquiet=experiment,
        hits=hits,
        accepted=enrollment,
        source_total_variation=float(tv),
        wrong_per_source=[float(1 - x[2]) for x in conditional],
    )


def public_words(path):
    patterns, local_pairs, words, scored_records = {}, 0, 0, 0
    with ZipFile(path / "records.zip") as z:
        spec = json.loads(z.read("protocol.json"))
        edges = spec["edges"]
        horizon = spec["horizon"]
        ports = len(spec["cell_labels"]) * 12
        # Bit k of each integer tracks trial k among eight independent native histories.
        for name, job in spec["jobs"].items():
            d = job["direction"]
            sender, receiver = (
                (spec["remote"], spec["home"]) if d else (spec["home"], spec["remote"])
            )
            times = np.frombuffer(z.read(name + "/times"), dtype="<u2").reshape(-1, 6)
            raw = np.frombuffer(z.read(name + "/public"), dtype=np.uint8).reshape(8, -1)
            public = np.unpackbits(raw, axis=1, bitorder="little")[
                :, : horizon * len(edges)
            ]
            signs = (
                np.packbits(public, axis=0, bitorder="little")[0]
                .reshape(horizon, -1)
                .tolist()
            )
            reached = [0] * ports
            reached[12 * sender] = 255
            local = np.full(8, 65535)
            routed = np.full(8, 65535)
            local_seen = routed_seen = now = 0
            steps = []
            for order in spec["order"]:
                steps.append(
                    [
                        (
                            idx,
                            *edges[idx],
                            int(receiver in [p // 12 for p in edges[idx]]),
                            all(p // 12 == receiver for p in edges[idx]),
                        )
                        for idx in order
                    ]
                )
            for t in range(horizon):
                for idx, a, b, inc, internal in steps[t % 2]:
                    now += inc
                    mark = signs[t][idx]
                    if not mark:
                        continue
                    connect = mark & (reached[a] | reached[b])
                    reached[a] |= connect
                    reached[b] |= connect
                    if internal:
                        for k in range(8):
                            if (mark & ~local_seen) & (1 << k):
                                local[k] = now
                            if (connect & ~routed_seen) & (1 << k):
                                routed[k] = now
                        local_seen |= mark
                        routed_seen |= connect
            assert now == 38 * horizon
            assert np.array_equal(times[:8, 0], local) and np.array_equal(
                times[:8, 1], routed
            )
            words += 8
            scored_records += len(times)
            if name.startswith("paired-") and job["cut"] and not job["release"]:
                other = name[:-1] + "1"
                assert z.read(name + "/local-words") == z.read(other + "/local-words")
                local_pairs += len(times)
            if name.startswith("fresh-d1-c6-b1"):
                patterns[job["release"]] = (
                    (times[:, :2] <= 38 * 64).sum(axis=0).tolist()
                )
    assert local_pairs == 768 and words == 416
    return dict(
        public_first_passage_histories=words,
        public_signs=words * horizon * len(edges),
        scored_times=scored_records,
        identical_coupled_cut_receiver_words=local_pairs,
        reverse_quiet_cut_sham_local_and_routed=patterns[0],
        reverse_quiet_cut_launch_local_and_routed=patterns[1],
    )


def decode_active(path):
    result = {}
    with ZipFile(path / "active-records.zip") as z:
        spec = json.loads(z.read("protocol.json"))["jobs"]
        groups = sorted({n.split("-k")[0] for n in spec})
        dtype = np.dtype([("t", "<u2"), ("sweep", "<u2"), ("features", "u1", (36,))])
        for key in groups:
            data = [
                [
                    np.frombuffer(z.read(f"{key}-k{k}-r{r}/records"), dtype=dtype)
                    for r in (0, 1)
                ]
                for k in (0, 1)
            ]
            for k in (0, 1):
                for r in (0, 1):
                    raw = np.frombuffer(
                        z.read(f"{key}-k{k}-r{r}/words"), dtype="<u4"
                    ).reshape(8, 12, 8)
                    features = np.stack(
                        (
                            np.bitwise_count(raw & 0x3FFFFFFF).sum(axis=2),
                            ((raw >> 30) & 1).sum(axis=2),
                            (raw >> 31).sum(axis=2),
                        ),
                        axis=-1,
                    ).reshape(8, 36)
                    assert np.array_equal(features, data[k][r]["features"][:8])
            tr, held = data
            labels = np.unique(np.r_[tr[0]["t"], tr[1]["t"]])
            c0, c1 = [
                np.searchsorted(np.sort(x["t"]), labels, side="right") for x in tr
            ]
            delta = c1 - c0
            i = np.argmax(np.abs(delta))
            earlier = delta[i] > 0
            # Registration gives a deterministic test for ties with no training separation.
            chosen_t = int(labels[i]) if delta[i] != 0 else -1
            if not np.any(delta):
                earlier = True

            def times_dec(x):
                return (x["t"] <= chosen_t) == earlier

            arrays = [v["features"].astype(np.float64) for v in tr]
            means = np.array([v.mean(axis=0) for v in arrays])
            pooled = np.mean([v.var(axis=0, ddof=1) for v in arrays], axis=0)
            weights = np.diff(means, axis=0)[0] / (1 + pooled)

            def linear(x):
                return ((x["features"] - means.mean(axis=0)) @ weights) > 0

            rows = {}
            for typ, fn in (("time", times_dec), ("counts", linear)):
                correct = [int((fn(held[r]) == r).sum()) for r in (0, 1)]
                n = len(held[0])
                # Independent Clopper–Pearson Bonferroni bands for 40 class successes.
                a = 0.01 / (2 * 40)
                lo = [beta.ppf(a, s, n - s + 1) if s else 0.0 for s in correct]
                hi = [beta.isf(a, s + 1, n - s) if s < n else 1.0 for s in correct]
                rows[typ] = dict(
                    correct=correct,
                    accuracy=sum(correct) / (2 * n),
                    joint99_CP=[np.mean(lo), np.mean(hi)],
                )
            result[key] = rows
    return result
